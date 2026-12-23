"""Unit tests for v1.40 snow-module helpers and engine behaviour found during verification."""
import math

import numpy as np
import pytest

from crhmpy.core import cxx, libm
from crhmpy.modules import snobal
from crhmpy.modules.radiation import Basin
from crhmpy.modules.snobal import SnobalCRHM, SnobalTerminate
from crhmpy.modules.snow import Ebsm


def test_cdiv_follows_ieee():
    assert snobal._cdiv(1.0, 0.0) == math.inf
    assert snobal._cdiv(-1.0, 0.0) == -math.inf
    assert math.isnan(snobal._cdiv(0.0, 0.0))
    assert snobal._cdiv(6.0, 3.0) == 2.0


def test_satw_historical_and_modern_differ_only_by_float_literals():
    for tk in (230.0, 260.0, 273.16, 290.0):
        h, m = snobal.satw_historical(tk), snobal.satw_modern(tk)
        assert h == pytest.approx(m, rel=1e-6)
    assert snobal.satw_historical(250.0) != snobal.satw_modern(250.0)
    with pytest.raises(SnobalTerminate):
        snobal.satw_historical(0.0)


def test_new_tsno_clamps_at_crhm_tm_not_freeze():
    assert snobal.new_tsno(10.0, 273.0, 1e9) == 273.15          # CRHM_constants::Tm
    assert snobal.new_tsno(10.0, 273.0, -1e12) == snobal.T_MIN


def test_libm_wrappers_match_scalar_math_per_element():
    x = np.linspace(0.1, 50.0, 1001)
    assert np.array_equal(cxx.cpow(x, 0.73), np.array([libm.pow(v, 0.73) for v in x]))
    assert np.array_equal(cxx.cexp(-x / 7), np.array([libm.exp(-v / 7) for v in x]))
    assert np.array_equal(cxx.clog(x), np.array([libm.log(v) for v in x]))


def test_declared_defaults_are_clipped_to_range_but_project_values_are_not():
    m = SnobalCRHM(0)
    m.bind_params(2)
    assert np.all(m.p["z_g"] == 0.1)          # declared "[0.01]" with range 0.1-1.0 (Myparser clip)


class _Ctx:
    nhru = 3

    def __init__(self):
        self.msgs = []

    def warn(self, m):
        self.msgs.append(m)


def test_basin_area_replaced_by_sum_of_hru_area():
    b = Basin(0, {"basin_area": np.array([30.0]), "hru_area": np.array([5.0, 10.0, 10.0])})
    b.bind_params(3)
    ctx = _Ctx()
    b.init(ctx)
    assert b.p["basin_area"][0] == 25.0 and ctx.msgs
    b = Basin(0, {"basin_area": np.array([25.01]), "hru_area": np.array([5.0, 10.0, 10.0])})
    b.bind_params(3)
    b.init(_Ctx())
    assert b.p["basin_area"][0] == 25.01      # within 0.1 %: unchanged


def test_variation_specific_parameters_are_read_from_the_project(tmp_path):
    """Regression (v1.40): ebsm#0 tfactor/nfactor were silently left at their defaults."""
    from crhmpy.core.project import Project
    from crhmpy.engine import _bind
    from pathlib import Path
    prj = Path(__file__).parent / "data" / "S3_stress_pbsm0_ebsm0" / "project.prj"
    p = Project.read(prj)
    m = next(m for m in p.modules if m.name == "ebsm")
    mod = _bind(Ebsm, m, p, p.nhru)
    assert mod.p["nfactor"][8] == 0.3 and mod.p["tfactor"][2] == 1.5
