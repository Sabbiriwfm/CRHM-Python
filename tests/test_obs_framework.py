"""Unit tests of the observation framework and obs module edge cases (v1.22)."""
from pathlib import Path

import numpy as np
import pytest

from crhmpy.core.obsdata import ObservationSet, _veto_freq, hru_obs_row
from crhmpy.core.observations import read_obs
from crhmpy.engine import run_python
from crhmpy.modules.base import Context
from crhmpy.modules.obs import Obs, harder_ratio, ice_bulb

DATA = Path(__file__).parent / "data"


def test_veto_freq_matches_upstream_table():
    assert [_veto_freq(f) for f in (0, 1, 2, 5, 7, 10, 24, 25, 30, 100, 300)] == \
        [1, 1, 2, 6, 8, 12, 24, 24, 24, 96, 288]   # ties go to the larger value, as upstream


def test_hru_obs_rows():
    assert [hru_obs_row(n) for n in ("t", "rh", "ea", "p", "ppt", "u", "Qsi", "obs_rain", "other")] == \
        [0, 0, 0, 1, 1, 2, 3, 3, 4]


def test_two_file_positioning():
    d = DATA / "O2_brandon_two_files"
    files = sorted(d.glob("*.obs"))
    hourly = next(f for f in files if "hourly" in f.name)
    daily = next(f for f in files if "daily" in f.name)
    s = ObservationSet([read_obs(hourly), read_obs(daily)])
    assert s.Freq == 24
    h, dly = s.sources
    assert (h.ModN, dly.ModN) == (1, 24)
    # daily file starts on day 0 at 00:00 -> IndxMin = floor((Dt1-DTstart)*1 + 0.5) = 0
    assert dly.IndxMin == 0
    assert s.var_source["ppt"] is dly and s.var_source["t"] is h


def test_hru_obs_default_is_a_series():
    o = Obs(0, {})
    o.bind_params(4)
    assert o.p["HRU_OBS"].shape == (5, 4)
    assert (o.p["HRU_OBS"] == np.array([1, 2, 3, 4])).all()


def test_ice_bulb_and_harder_are_physical():
    assert ice_bulb(0.0, 100.0, 101.3) == pytest.approx(0.0, abs=1e-12)
    assert ice_bulb(5.0, 50.0, 101.3) < 5.0
    assert harder_ratio(10.0, 80.0) > 0.99 and harder_ratio(-10.0, 80.0) < 0.01


def _project_with(tmp_path, obs_lines, modules=("basin CRHM 02/24/12", "global CRHM 12/19/19", "obs CRHM 04/17/18"),
                  dates=("1973 1 1", "1973 1 3")):
    obs = tmp_path / "x.obs"
    obs.write_text("\n".join(obs_lines) + "\n")
    prj = tmp_path / "x.prj"
    prj.write_text("\n".join([
        "test", "###### Version: CRHM 04/12/21", "Dimensions:", "######", "nhru 1", "nlay 2", "nobs 1", "######",
        "Macros:", "######", "######", "Observations:", "######", str(obs), "######",
        "Dates:", "######", *dates, "######", "Modules:", "######", *modules, "######",
        "Parameters:", "######", "######", "Display_Variable:", "######", "obs hru_t 1", "######"]) + "\n")
    return prj


def _rows(days, cols):
    out = []
    for d in range(1, days + 1):
        for h in range(1, 25):
            out.append(f"1973 1 {d} {h} 0 " + " ".join(cols))
    return out


def test_ea_without_rh_is_rejected_like_upstream(tmp_path):
    prj = _project_with(tmp_path, ["x", "t 1 (C)", "ea 1 (kPa)", "u 1 (m/s)", "p 1 (mm)", "#####"]
                        + _rows(3, ["1", "0.5", "2", "0"]))
    with pytest.raises(ValueError, match="ea instead of RH"):
        run_python(prj)


def test_missing_precipitation_is_rejected(tmp_path):
    prj = _project_with(tmp_path, ["x", "t 1 (C)", "rh 1 (%)", "u 1 (m/s)", "#####"] + _rows(3, ["1", "50", "2"]))
    with pytest.raises(ValueError, match="No precipitation data"):
        run_python(prj)


def test_obs1_requires_daily_data(tmp_path):
    prj = _project_with(tmp_path, ["x", "t 1 (C)", "t_max 1 (C)", "t_min 1 (C)", "rh 1 (%)", "u 1 (m/s)",
                                   "p 1 (mm)", "#####"] + _rows(3, ["1", "2", "0", "50", "2", "0"]),
                        modules=("basin CRHM 02/24/12", "global CRHM 12/19/19", "obs#1 CRHM 04/17/18"))
    with pytest.raises(ValueError, match="only works with daily data"):
        run_python(prj)


def test_end_after_last_observation_is_rejected(tmp_path):
    prj = _project_with(tmp_path, ["x", "t 1 (C)", "rh 1 (%)", "u 1 (m/s)", "p 1 (mm)", "#####"]
                        + _rows(3, ["1", "50", "2", "0"]), dates=("1973 1 1", "1973 1 9"))
    with pytest.raises(ValueError, match="End Time after last Observation"):
        run_python(prj)


def test_small_project_runs(tmp_path):
    prj = _project_with(tmp_path, ["x", "t 1 (C)", "rh 1 (%)", "u 1 (m/s)", "p 1 (mm)", "#####"]
                        + _rows(3, ["-1", "50", "0", "1"]))
    df = run_python(prj)
    assert len(df) == 48 and (df["hru_t(1)"] == -1.0).all()
