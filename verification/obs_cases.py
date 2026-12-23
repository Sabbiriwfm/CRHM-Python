"""Independent end-to-end verification cases for the ``obs`` module (v1.22).

In every case the Python engine reads the ``.prj`` and ``.obs`` files itself;
nothing is forced from the C++ run.  The C++ reference is the historical
engine (crhmcode 72c845a9) built with 17-digit output.

Synthetic stations are deterministic transformations of the upstream
regression observation records (Bad Lake, Brandon, Yorkton/Smith Creek);
they are verification forcing, not measurements.
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import List, Sequence, Tuple

import numpy as np

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cases import RAD_GLOBAL, RAD_LONGVT, UPSTREAM_PROJECTS, Case, minimal_project  # noqa: E402
from crhmpy.core.observations import read_obs  # noqa: E402
from crhmpy.core.timebase import decode_datetime  # noqa: E402
from reference import derive_project  # noqa: E402

OBS_VARS = ("hru_t hru_rh hru_ea hru_estar hru_u hru_p hru_rain hru_snow Pa cumhru_rain cumhru_snow "
            "cumhru_snow_meas hru_tmax hru_tmin hru_tmean hru_eamean hru_umean hru_rhmean hru_newsnow").split()

BASIN = "basin CRHM 02/24/12"
GLOBAL = "global CRHM 12/19/19"
OBS = "obs CRHM 04/17/18"


def write_obs(path: Path, description: str, columns: Sequence[Tuple[str, str, np.ndarray]],
              times: np.ndarray, decimal: bool = False, filters: Sequence[str] = ()) -> None:
    """columns: (name, units, array (T,) or (T, cnt))."""
    cols = [(n, u, np.asarray(a, float).reshape(len(times), -1)) for n, u, a in columns]
    lines = [description]
    for name, units, a in cols:
        lines.append(f"{name} {a.shape[1]} ({units})")
    lines += list(filters)
    lines.append("#" * 40)
    for k, dt in enumerate(times):
        vals = " ".join(repr(float(x)) for _, _, a in cols for x in a[k])
        if decimal:
            lines.append(f"{dt:.5f} {vals}")
        else:
            y, m, d, h, mi = decode_datetime(dt)
            if h == 0 and mi == 0:
                y, m, d, h, mi = decode_datetime(dt - 1.0)
                h = 24
            lines.append(f"{y} {m} {d} {h} {mi} {vals}")
    path.write_text("\n".join(lines) + "\n")


def _stations(bl):
    """Deterministic multi-station hourly forcing from upstream badlake.obs."""
    T = bl.times
    t = bl.data["t"][:, 0]
    rh = bl.data["rh"][:, 0]
    u = bl.data["u"][:, 0]
    ppt = bl.data["ppt"][:, 0]
    qsi = bl.data["Qsi"][:, 0]
    hour = np.round((T - np.floor(T)) * 24) % 24
    t3 = np.column_stack([t, t - 3.0, t + 1.7])
    rh3 = np.column_stack([rh, np.clip(rh * 0.9, 5, 100), np.clip(rh + 6.0, 5, 100)])
    u2 = np.column_stack([u, u * 1.3 + 0.2 * (hour % 3)])
    shape = 1.0 + 0.5 * np.sin(2 * np.pi * hour / 24.0)
    p2 = np.column_stack([ppt / 24.0 * shape, ppt / 24.0 * 0.8 * (hour % 2)])
    return T, t3, rh3, u2, p2, qsi, ppt


def _daily_ppt(T, ppt_hourly, freq):
    """Daily file (00:00 time stamps) holding the first interval of each day."""
    nday = len(T) // freq
    d = np.floor(T[0]) + np.arange(nday, dtype=float)
    first = ppt_hourly[:nday * freq:freq]
    return d, np.column_stack([first, first * 1.2])


GEOM = dict(
    lat=[51.3, 51.3, 50.0, 49.5, 52.0, 53.1, 51.0, 50.6, 54.0, 49.0, 51.9, 52.4],
    elev=[637, 400, 900, 1200, 637, 1500, 250, 2000, 800, 1000, 637, 3000],
    hru_obs_t=[1, 2, 3, 1, 2, 3, 5, 1, 2, 3, 1, 9],
    hru_obs_p=[1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 4, 1],
    hru_obs_u=[1, 2, 1, 2, 1, 2, 3, 1, 2, 1, 2, 1],
    obs_elev_t=[637, 500, 700, 637, 637, 800, 637, 900, 637, 1000, 637, 637],
    obs_elev_p=[637, 637, 400, 637, 900, 637, 637, 1200, 637, 637, 637, 2000],
    lapse=[0.75, 0.6, 0.98, 0.5, 0.0, 1.2, 0.75, 0.65, 2.0, 0.3, 0.75, 0.9],
    padj=[0.0, 0.05, -0.02, 0.1, 0.0, 0.2, -0.1, 0.03, 0.0, 1.0, -1.0, 0.07],
    elevchng=[0, 1, 1, 0, 1, 0, 1, 1, 0, 1, 0, 1],
    catch=[0, 1, 2, 3, 0, 1, 2, 3, 0, 1, 2, 3],
    srd=[0, 0, 1, 1, 2, 2, 0, 1, 2, 0, 1, 2],
    distrib=[1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0],
    allrain=[4.0, 2.0, 0.5, 3.0, 4.0, 6.0, 1.0, 2.5, 4.0, 10.0, 0.0, 3.5],
    allsnow=[0.0, -1.0, 0.0, -2.0, 0.0, 1.0, -0.5, 0.0, -10.0, 2.0, -1.0, 0.5],
)


def _stress_params(clim: bool) -> list:
    g = GEOM
    n = len(g["lat"])
    hru_obs = g["hru_obs_t"] + g["hru_obs_p"] + g["hru_obs_u"] + [1] * n + [1] * n
    pars = [("Shared", "hru_lat", g["lat"]), ("Shared", "hru_elev", g["elev"]),
            ("Shared", "hru_area", [1] * n), ("Shared", "basin_area", [n]),
            ("Shared", "hru_GSL", [0] * n), ("Shared", "hru_ASL", [0] * n),
            ("obs", "HRU_OBS", hru_obs), ("obs", "obs_elev", g["obs_elev_t"] + g["obs_elev_p"]),
            ("obs", "lapse_rate", g["lapse"]), ("obs", "precip_elev_adj", g["padj"]),
            ("obs", "ElevChng_flag", g["elevchng"]), ("obs", "catchadjust", g["catch"]),
            ("obs", "snow_rain_determination", g["srd"]), ("obs", "ppt_daily_distrib", g["distrib"]),
            ("obs", "tmax_allrain", g["allrain"]), ("obs", "tmax_allsnow", g["allsnow"])]
    if clim:
        pars += [("obs", "ClimChng_t", [0, 2.0, -1.5, 0, 4.0, 0, -3.0, 1.0, 0, 6.0, -0.5, 2.5]),
                 ("obs", "ClimChng_precip", [1, 1.1, 0.8, 1, 1.5, 1, 0.9, 1.2, 1, 2.0, 0.0, 1.05]),
                 ("obs", "ClimChng_flag", [0, 1, 0, 1, 1, 0, 1, 0, 1, 1, 0, 1])]
    return pars


def build_obs_cases(upstream_root: Path, work: Path) -> List[Case]:
    work.mkdir(parents=True, exist_ok=True)
    proj = Path(upstream_root) / UPSTREAM_PROJECTS
    cases: List[Case] = []
    disp_obs = [("obs", v) for v in OBS_VARS]
    disp_rad = [("global", v) for v in RAD_GLOBAL] + [("calcsun", "hru_SunAct")]

    # O1 - upstream Bad Lake project, its own obs parameters, + calcsun/longVt
    o1 = work / "O1_badlake_hourly.prj"
    derive_project(proj / "badlake.prj", o1, [proj / "badlake.obs"],
                   [BASIN, GLOBAL, OBS, "calcsun CRHM 10/01/13", "longVt CRHM 04/04/22"],
                   disp_obs + disp_rad + [("longVt", v) for v in RAD_LONGVT])
    cases.append(Case("O1_badlake_hourly", o1, [], [], OBS_VARS + RAD_GLOBAL + ["hru_SunAct"] + RAD_LONGVT,
                      "Upstream Bad Lake project (3 HRUs, 1973-1976, hourly, ea filter, ElevChng_flag=1); "
                      "obs + calcsun#0 + longVt#0 run independently."))

    # O2 - upstream Brandon project: hourly t/u/rh file + daily ppt file (ModN=24), 58 HRUs
    o2 = work / "O2_brandon_two_files.prj"
    derive_project(proj / "Brandon_all_wetland_hru_0_pct.prj", o2,
                   [proj / "Brandon_hourly_t_u_rh_1960-2006.obs", proj / "Brandon_daily_ppt_1960-2006.obs"],
                   [BASIN, GLOBAL, OBS], disp_obs, dates=("1960 1 1", "1963 1 1"))
    cases.append(Case("O2_brandon_two_files", o2, [], [], OBS_VARS,
                      "Upstream Brandon project parameters (58 HRUs), hourly + daily precipitation file, 1960-1962."))

    # O3 - Yorkton hourly + Smith Creek daily ppt (decimal times), run starts after file start
    g = GEOM
    n = len(g["lat"])
    o3 = work / "O3_smithcreek_decimal_two_files.prj"
    minimal_project(o3, n, [proj / "Yorkton_hourly_trhu_1Jan1953-30Oct2007.obs",
                            proj / "SmithCreek_compiled_daily_ppt_1Jan1953-30Oct2007.obs"],
                    ("1955 10 1", "1958 1 1"), [BASIN, GLOBAL, OBS], _stress_params(False), disp_obs)
    cases.append(Case("O3_smithcreek_decimal_two_files", o3, [], [], OBS_VARS,
                      "Upstream Yorkton hourly + Smith Creek daily ppt (decimal TDateTime); 12 HRUs with "
                      "elevation/lapse/precip-elevation/catch/snow-rain/distribution combinations; run starts "
                      "1955-10-01, 2.75 years after the files."))

    # O4/O5 - multi-station hourly + daily ppt, 12 HRUs; without / with climate-change offsets
    bl = read_obs(proj / "badlake.obs")
    T, t3, rh3, u2, p2, qsi, ppt = _stations(bl)
    h_obs = work / "O_stations_hourly.obs"
    write_obs(h_obs, "Derived multi-station hourly record from upstream badlake.obs (CRHM-Python verification)",
              [("t", "C", t3), ("rh", "%", rh3), ("u", "m/s", u2), ("p", "mm", p2), ("Qsi", "W/m^2", qsi)], T)
    dT, dppt = _daily_ppt(T, ppt, 24)
    d_obs = work / "O_stations_daily_ppt.obs"
    write_obs(d_obs, "Derived two-station daily ppt from upstream badlake.obs (CRHM-Python verification)",
              [("ppt", "mm", dppt)], dT)
    mods = [BASIN, GLOBAL, OBS, "calcsun#1 CRHM 10/01/13", "longVt CRHM 04/04/22"]
    disp45 = disp_obs + disp_rad + [("longVt", v) for v in RAD_LONGVT]
    for name, clim, note in (("O4_stations_hourly", False, "no climate offsets (do_t_day, do_rh_day, do_p, do_ppt)"),
                             ("O5_stations_hourly_climate", True,
                              "with ClimChng_t/ClimChng_precip/ClimChng_flag (the *_Clim corrections)")):
        prj = work / f"{name}.prj"
        minimal_project(prj, n, [h_obs, d_obs], ("1973 1 1", "1975 1 1"), mods, _stress_params(clim), disp45)
        cases.append(Case(name, prj, [], [], OBS_VARS + RAD_GLOBAL + ["hru_SunAct"] + RAD_LONGVT,
                          "12 HRUs, 3 t/rh stations, 2 u and p stations, 2-station daily ppt file, HRU_OBS "
                          "values above the station count (clamped), all catchadjust/snow_rain_determination/"
                          f"ppt_daily_distrib options; {note}; calcsun#1 + longVt#0."))

    # O6 - 3-hourly version (Freq=8) with daily ppt file (ModN=8)
    sel = np.arange(2, len(T), 3)
    h3 = work / "O_stations_3hourly.obs"
    write_obs(h3, "Derived 3-hourly multi-station record (CRHM-Python verification)",
              [("t", "C", t3[sel]), ("rh", "%", rh3[sel]), ("u", "m/s", u2[sel]), ("p", "mm", p2[sel] * 3),
               ("Qsi", "W/m^2", qsi[sel])], T[sel])
    o6 = work / "O6_stations_3hourly_climate.prj"
    minimal_project(o6, n, [h3, d_obs], ("1973 1 1", "1975 1 1"), mods, _stress_params(True), disp45)
    cases.append(Case("O6_stations_3hourly_climate", o6, [], [], OBS_VARS + RAD_GLOBAL + ["hru_SunAct"] + RAD_LONGVT,
                      "As O5 at 3-hourly (Freq=8) with the daily ppt file (ModN=8)."))

    # O7 - obs#1: daily t_max/t_min (Freq=1, decimal times)
    nday = len(T) // 24
    dd = np.floor(T[0]) + np.arange(nday, dtype=float)
    day = lambda x: x[:nday * 24].reshape(nday, 24, -1)  # noqa: E731
    tmax = day(t3).max(axis=1)
    tmin = day(t3).min(axis=1)
    d1 = work / "O_daily_tmaxmin.obs"
    write_obs(d1, "Derived daily record with t_max/t_min (CRHM-Python verification)",
              [("t", "C", day(t3).mean(axis=1)), ("t_max", "C", tmax), ("t_min", "C", tmin),
               ("rh", "%", day(rh3).mean(axis=1)), ("u", "m/s", day(u2).mean(axis=1)),
               ("ppt", "mm", dppt[:nday])], dd, decimal=True)
    o7 = work / "O7_daily_obs1.prj"
    minimal_project(o7, n, [d1], ("1973 1 1", "1975 12 31"), [BASIN, GLOBAL, "obs#1 CRHM 04/17/18"],
                    _stress_params(True), disp_obs)
    cases.append(Case("O7_daily_obs1", o7, [], [], OBS_VARS,
                      "obs#1 (daily t_max/t_min, Freq=1, decimal TDateTime), climate offsets on; includes the "
                      "upstream ppt_daily_distrib=0 behaviour at Freq=1."))

    # O8 - obs#2: rain and snow observations
    rain = np.column_stack([p2[:, 0] * (t3[:, 0] > 0), p2[:, 1] * (t3[:, 1] > 1)])
    snow = np.column_stack([p2[:, 0] * (t3[:, 0] <= 0), p2[:, 1] * (t3[:, 1] <= 1)])
    h8 = work / "O_rain_snow_hourly.obs"
    write_obs(h8, "Derived hourly rain/snow observations (CRHM-Python verification)",
              [("t", "C", t3), ("rh", "%", rh3), ("u", "m/s", u2), ("obs_rain", "mm", rain),
               ("obs_snow", "mm", snow)], T)
    v01_only = {"catchadjust", "snow_rain_determination", "ppt_daily_distrib", "tmax_allrain", "tmax_allsnow"}
    pars8 = []
    for mod, nm, vals in _stress_params(False):
        if nm in v01_only:
            continue                     # declared for obs#0/#1 only
        if nm == "HRU_OBS":
            vals = GEOM["hru_obs_t"] + GEOM["hru_obs_p"] + GEOM["hru_obs_u"] + GEOM["hru_obs_p"] + [1] * n
        pars8.append((mod, nm, vals))
    o8 = work / "O8_rain_snow_obs2.prj"
    minimal_project(o8, n, [h8], ("1973 1 1", "1975 1 1"), [BASIN, GLOBAL, "obs#2 CRHM 04/17/18"], pars8, disp_obs)
    cases.append(Case("O8_rain_snow_obs2", o8, [], [], OBS_VARS,
                      "obs#2 (obs_rain/obs_snow through HRU_OBS row 4), 12 HRUs, 2 stations, hourly."))
    return cases
