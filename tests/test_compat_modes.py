"""Historical / modern compatibility modes, parameter forcing and output rules (v1.30)."""
import math
import warnings
from pathlib import Path

import numpy as np
import pytest

from crhmpy.core.project import Project
from crhmpy.engine import run_forced, run_python
from crhmpy.modules.base import UnsupportedModuleError
from crhmpy.modules.canopy import CanopyClearing
from crhmpy.modules.obs import Obs

DATA = Path(__file__).parent / "data"
O4 = DATA / "O4_stations_hourly" / "project.prj"


def test_unknown_compat_mode_is_rejected():
    with pytest.raises(UnsupportedModuleError):
        Obs(0, {}, compat="2024")
    with pytest.raises(UnsupportedModuleError):
        run_python(O4, compat="newest")


def _with_catch(tmp_path, values):
    p = Project.read(O4)
    pars = p.sections["Parameters"]
    i = next(k for k, ln in enumerate(pars) if ln.split()[:2] == ["obs", "catchadjust"])
    j = i + 1
    while j < len(pars) and pars[j].strip() and pars[j].split()[0][0] in "0123456789-.":
        j += 1
    p.set_section("Parameters", pars[:i + 1] + [" ".join(str(v) for v in values)] + pars[j:])
    out = tmp_path / "project.prj"
    p.write(out)
    for o in p.observation_paths():
        (tmp_path / Path(o).name).write_bytes((O4.parent / Path(o).name).read_bytes())
    return out


def test_kochendorfer_exists_only_in_modern_mode(tmp_path):
    n = Project.read(O4).nhru
    prj = _with_catch(tmp_path, [4] * n)
    with pytest.raises(ValueError, match="modern"):
        run_python(prj)
    df = run_python(prj, compat="modern")
    assert np.isfinite(df["hru_p(1)"]).all()


def test_modes_differ_where_upstream_differs():
    """O4 exercises the mixed-phase rain formula and catchadjust 1..3."""
    hist = run_python(O4)
    mod = run_python(O4, compat="modern")
    n = Project.read(O4).nhru
    cols = [f"cumhru_rain({h + 1})" for h in range(n)]
    assert not np.array_equal(hist[cols].to_numpy(), mod[cols].to_numpy())
    # temperature is not touched by either change
    t = [f"hru_t({h + 1})" for h in range(n)]
    assert np.array_equal(hist[t].to_numpy(), mod[t].to_numpy())


def test_canopy_unloading_coefficients():
    # historical: c = 0.678/(24*7*24/Freq) with C++ integer division
    for F, div in ((24, 168), (8, 504), (1, 4032)):
        assert (24 * 7 * 24) // F == div
    # modern: U = -log(0.678)/(24*7*Freq/24) = -log(0.678)/(7*Freq)
    assert math.isclose(-math.log(0.678) / ((24 * 7 * 24) // 24), -math.log(0.678) / 168)
    assert "modern" in CanopyClearing.compat_modes


def test_out_of_range_project_parameter_warns_and_is_kept():
    m = CanopyClearing(0, {"LAI": [0.001, 2.0]})
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        m.bind_params(2)
    assert any("LAI" in str(x.message) for x in w)
    assert m.p["LAI"][0] == 0.001          # upstream keeps project values unclipped


def test_parameter_forcing_reaches_module(tmp_path):
    """param:<name> forces a parameter before a module runs (verification aid; v1.30 used it
    for the pbsm-written inhibit_evap, which Python pbsm computes since v1.40)."""
    case = DATA / "C2_stress_canopy0"
    import json
    import numpy as np
    from crhmpy.engine import run_forced
    meta = json.loads((case / "case.json").read_text())
    ref = dict(np.load(case / "reference.npz"))
    base = [(v, ref[v], lag, mod) for v, lag, mod in meta["forced_inputs"]]
    T, n = ref["hru_evap"].shape
    out = {}
    for val in (0.0, 1.0):
        f = base + [("param:inhibit_evap", np.full((T, n), val), 0, "CanopyClearing")]
        df = run_forced(case / "project.prj", f)
        out[val] = df[[f"intcp_evap({h + 1})" for h in range(n)]].to_numpy()
    assert not np.array_equal(out[0.0], out[1.0])
