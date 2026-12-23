"""Verification cases for intcp, albedo, CanopyClearing, Annandale and walmsley_wind.

Every case is a CRHM project run on the historical 17-digit C++ engine.
The Python engine then runs the *translated* modules of the same project in
the same order (``crhmpy.engine.run_forced``).  Since v1.40 the snow modules
(pbsm, ebsm) are translated, so ``SWE`` (and the shared ``inhibit_evap``
that pbsm rewrites) is computed by Python and compared, no longer injected.
The only variable still injected from the C++ output is

* ``hru_evap`` (evap/evap_Resist, not translated) - previous interval's
  value, read by ``CanopyClearing``.  C1 and C8 have no forced input at all.

v1.30 injected SWE as well; ``FORCED_SWE_V130`` documents that setup.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Sequence, Tuple

import numpy as np

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cases import RAD_GLOBAL, RAD_LONGVT, RAD_NETALL, UPSTREAM_PROJECTS, minimal_project  # noqa: E402
from crhmpy.core.observations import read_obs  # noqa: E402
from crhmpy.engine import TRANSLATED  # noqa: E402
from obs_cases import BASIN, GLOBAL, OBS, OBS_VARS, GEOM, _daily_ppt, _stations, _stress_params, write_obs  # noqa: E402
from reference import derive_project  # noqa: E402

INTCP = "net_rain cumnet_rain net_snow cumnet_snow net_p intcp_evap".split()
ALBEDO = "Albedo meltflag winter net_snowD newsnowcnt".split()
# Ts, Qnsn, Qsisn, Qlisn, Qlosn are declared observations (declobs): the command-line engine
# cannot write them, so they are checked through Qnsn_Var/Qsisn_Var/Qlisn_Var (Qnsn = Qlisn - Qlosn(Ts) + ...).
CANOPY = ("Qnsn_Var Qsisn_Var Qlisn_Var k Tauc ra drip_cpy direct_rain net_rain "
          "cum_net_rain Subl_Cpy cum_Subl_Cpy Pevap rain_load Snow_load direct_snow SUnload SUnload_H2O "
          "cum_SUnload_H2O cum_SUnload net_snow cum_net_snow net_p u_FHt Cc intcp_evap cum_intcp_evap").split()
ANNAN1 = "hru_SunAct QsiA_Var QsiD_Var QsiS_Var".split()
ANNAN0 = ["hru_SunAct"]          # QsiA/QsiD/QsiS are declared observations (checked through hru_SunAct)
WALMSLEY = "hru_Uadjust hru_Uchange WR".split()
OUTS = {"global": RAD_GLOBAL, "obs": OBS_VARS, "calcsun": ["hru_SunAct"], "longVt": RAD_LONGVT,
        "netall": RAD_NETALL, "intcp": INTCP, "albedo": ALBEDO, "CanopyClearing": CANOPY,
        "walmsley_wind": WALMSLEY}

M = dict(intcp="intcp CRHM 02/24/15", pbsm="pbsm CRHM 11/20/17", ebsm="ebsm CRHM 01/18/16",
         netall="netall CRHM 03/22/16", albedo="albedo CRHM 08/11/11", calcsun1="calcsun#1 CRHM 10/01/13",
         calcsun="calcsun CRHM 10/01/13", longVt="longVt CRHM 04/04/22", longVt2="longVt#2 CRHM 04/04/22",
         annan1="Annandale#1 CRHM 07/14/11", annan0="Annandale CRHM 07/14/11",
         walmsley="walmsley_wind CRHM 07/30/08")
TAIL = ["crack CRHM 03/31/20", "evap CRHM 09/26/13", "Soil CRHM 02/01/21", "Netroute CRHM 06/20/18"]


SNOW_CMP = ["SWE"]
# v1.30 setup, kept for the record: SWE (pbsm/ebsm) injected for CanopyClearing (lag 1) and albedo (lag 0),
# and inhibit_evap derived from the reference SWE for C9.
FORCED_SWE_V130 = [("SWE", 1, "CanopyClearing"), ("SWE", 0, "albedo"),
                   ("param:inhibit_evap", 1, "CanopyClearing", "SWE>0")]

DERIVED = {
    # pbsm (Classpbsm.cpp, end of run): inhibit_evap = 1 if SWE > 0 else 0
    "SWE>0": lambda ref: (ref["SWE"] > 0.0).astype(float),
}


def forced_inputs(forced, ref):
    """``(variable, lag, module[, derivation])`` -> run_forced items with values."""
    out = []
    for f in forced:
        var, lag, mod = f[:3]
        vals = DERIVED[f[3]](ref) if len(f) > 3 else ref[var]
        out.append((var, vals, lag, mod))
    return out


@dataclass
class ForcedCase:
    name: str
    prj: Path
    forced: List[tuple]                         # (variable, lag, before module[, derivation])
    compare: List[str]
    notes: str = ""


def _display(mods: Sequence[str]):
    out = []
    for spec in mods:
        name = spec.split()[0]
        base, _, var = name.partition("#")
        if base == "Annandale":
            vs = ANNAN1 if var == "1" else ANNAN0
        elif base == "obs" and var == "1":
            vs = OBS_VARS
        else:
            vs = OUTS.get(base, [])
        out += [(base, v) for v in vs]
    seen, uniq = set(), []
    for m, v in out:
        if v not in seen:
            seen.add(v)
            uniq.append((m, v))
    return uniq


def _compare_list(disp):
    return [v for _, v in disp]


def _with_forced(disp, evap_module=None):
    extra = [("pbsm", "SWE")] + ([(evap_module, "hru_evap")] if evap_module else [])
    return disp + extra


CANOPY_PARAMS = dict(
    CanopyClearing=[0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0],
    LAI=[0.1, 0.5, 1.0, 2.2, 3.5, 5.0, 8.0, 20.0, 2.0, 2.0, 1.5, 4.0],
    Ht=[0.5, 2.0, 5.0, 10.0, 15.0, 20.0, 25.0, 12.0, 1.0, 0.3, 30.0, 8.0],
    Zwind=[10, 10, 10, 10, 10, 20, 30, 10, 10, 10, 40, 10],
    Zref=[1.5, 2.0, 1.5, 3.0, 1.5, 2.0, 5.0, 1.5, 1.5, 1.5, 10.0, 2.0],
    Z0snow=[0.01, 0.001, 0.005, 0.0001, 0.01, 0.002, 0.01, 0.0005, 0.01, 0.01, 0.003, 0.01],
    Sbar=[6.6, 0.0, 3.0, 6.6, 10.0, 6.6, 6.6, 20.0, 6.6, 6.6, 1.0, 8.0],
    Zvent=[0.75, 0.5, 0.0, 1.0, 0.75, 0.3, 0.9, 0.75, 0.75, 0.75, 0.6, 0.2],
    unload_t=[1.0, 0.0, -2.0, 1.0, 3.0, 1.0, 1.0, 0.0, 1.0, 1.0, -5.0, 2.0],
    unload_t_water=[4.0, 3.0, 2.0, 4.0, 6.0, 4.0, 4.0, 3.0, 4.0, 4.0, 0.0, 5.0],
    inhibit_evap=[0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1],
    Alpha_c=[0.1, 0.05, 0.2, 0.1, 0.15, 0.1, 0.08, 0.12, 0.1, 0.1, 0.2, 0.05],
    B_canopy=[0.038, 0.023, 0.0, 0.2, 0.038, 0.1, 0.038, 0.05, 0.038, 0.038, 0.15, 0.0],
)
OTHER_PARAMS = [
    ("walmsley_wind", "A", [0.0, 2.5, 3.0, 3.5, 4.0, 4.4, 0.0, 2.5, 3.0, 3.5, 4.0, 4.4]),
    ("walmsley_wind", "B", [0.0, 0.8, 2.0, 1.55, 1.6, 1.1, 0.0, 0.8, 2.0, 1.55, 1.6, 1.1]),
    ("walmsley_wind", "L", [1000, 100, 500, 40, 2000, 1e5, 1000, 300, 800, 60, 5000, 1e6]),
    ("walmsley_wind", "Walmsley_Ht", [0, 10, 50, -20, 100, 300, 0, 25, -100, 5, 800, -1000]),
    ("Annandale", "krs", [0.16, 0.19, 0.15, 0.2, 0.17, 0.16, 0.18, 0.16, 0.19, 0.15, 0.2, 0.16]),
    ("albedo", "Albedo_bare", [0.17, 0.2, 0.1, 0.25, 0.17, 0.15, 0.3, 0.17, 0.12, 0.17, 0.2, 0.17]),
    ("albedo", "Albedo_snow", [0.85, 0.9, 0.8, 0.75, 0.85, 0.95, 0.7, 0.85, 0.88, 0.85, 0.9, 0.82]),
]
SOUTH_LAT = [51.3, 51.3, 50.0, 49.5, -45.0, 53.1, 51.0, -33.0, 54.0, 49.0, -51.9, 52.4]


def _stress(clim=False, lat=None):
    pars = [x for x in _stress_params(clim) if x[1] != "hru_lat"]
    pars.append(("Shared", "hru_lat", lat or SOUTH_LAT))
    for k, v in CANOPY_PARAMS.items():
        pars.append(("CanopyClearing", k, v))
    return pars + OTHER_PARAMS


def build_canopy_cases(upstream_root: Path, work: Path) -> List[ForcedCase]:
    work.mkdir(parents=True, exist_ok=True)
    proj = Path(upstream_root) / UPSTREAM_PROJECTS
    cases: List[ForcedCase] = []
    EVAP_C = ("hru_evap", 1, "CanopyClearing")

    # C1 - upstream Bad Lake: intcp, netall with Python albedo; albedo last
    mods = [BASIN, GLOBAL, OBS, M["calcsun"], M["intcp"], M["pbsm"], M["ebsm"], M["netall"]] + TAIL + [M["albedo"]]
    disp = _display(mods)
    c1 = work / "C1_badlake_intcp_albedo_netall.prj"
    derive_project(proj / "badlake.prj", c1, [proj / "badlake.obs"], mods, _with_forced(disp))
    cases.append(ForcedCase("C1_badlake_intcp_albedo_netall", c1, [], _compare_list(disp) + SNOW_CMP,
                            "Upstream Bad Lake (3 HRUs, 1973-1976): obs, calcsun, intcp, pbsm, ebsm, netall and albedo "
                            "in Python; no forced input (crack/evap/Soil/Netroute after them are not run)."))

    # stress observation file: badlake-derived stations + Qli
    bl = read_obs(proj / "badlake.obs")
    T, t3, rh3, u2, p2, qsi, ppt = _stations(bl)
    qli = 0.78 * 5.67e-8 * (t3[:, :1] + 273.15) ** 4 + 15.0 * (rh3[:, :1] / 100.0)
    h_obs = work / "C_stations_hourly.obs"
    write_obs(h_obs, "Derived multi-station hourly record with Qli (CRHM-Python verification)",
              [("t", "C", t3), ("rh", "%", rh3), ("u", "m/s", u2), ("p", "mm", p2), ("Qsi", "W/m^2", qsi),
               ("Qli", "W/m^2", qli)], T)
    dT, dppt = _daily_ppt(T, ppt, 24)
    d_obs = work / "C_stations_daily_ppt.obs"
    write_obs(d_obs, "Derived two-station daily ppt (CRHM-Python verification)", [("ppt", "mm", dppt)], dT)
    n = len(GEOM["lat"])
    specs = [
        ("C2_stress_canopy0", "CanopyClearing CRHM 04/05/19", [M["calcsun1"], M["longVt"]],
         "CanopyClearing#0 (Qsi and Qli observations), calcsun#1, longVt#0, walmsley_wind."),
        ("C3_stress_canopy1", "CanopyClearing#1 CRHM 04/05/19", [M["calcsun1"], M["longVt"]],
         "CanopyClearing#1 (Qsi observation, QliVt_Var from longVt)."),
        ("C4_stress_canopy2", "CanopyClearing#2 CRHM 04/05/19", [M["annan1"], M["longVt2"]],
         "CanopyClearing#2 (QsiS_Var from Annandale#1, Qli observation), longVt#2."),
        ("C5_stress_canopy3", "CanopyClearing#3 CRHM 04/05/19", [M["annan1"], M["longVt2"]],
         "CanopyClearing#3 (QsiS_Var from Annandale#1, QliVt_Var from longVt#2) - the Brandon/Smith Creek setup."),
        ("C6_stress_canopy4", "CanopyClearing#4 CRHM 04/05/19", [M["annan1"], M["longVt2"]],
         "CanopyClearing#4 (QsiA_Var from Annandale#1, QliVt_Var)."),
    ]
    for name, canopy, rad, note in specs:
        mods = [BASIN, GLOBAL, OBS] + rad + [M["walmsley"], canopy, M["netall"], M["pbsm"], M["ebsm"]] + TAIL + [M["albedo"]]
        disp = _display(mods)
        prj = work / f"{name}.prj"
        minimal_project(prj, n, [h_obs, d_obs], ("1973 1 1", "1975 1 1"), mods, _stress(clim=(name == "C5_stress_canopy3")), _with_forced(disp, "evap"))
        cases.append(ForcedCase(name, prj, [EVAP_C], _compare_list(disp) + SNOW_CMP,
                                "12 HRUs (3 in the southern hemisphere for albedo), canopy and clearing HRUs, LAI 0.1-20, "
                                "Ht 0.3-30 m (some above Zwind), Sbar 0-20, both evaporation options; " + note))

    # C7 - 3-hourly CanopyClearing#3 chain
    sel = np.arange(2, len(T), 3)
    h3 = work / "C_stations_3hourly.obs"
    write_obs(h3, "Derived 3-hourly multi-station record with Qli (CRHM-Python verification)",
              [("t", "C", t3[sel]), ("rh", "%", rh3[sel]), ("u", "m/s", u2[sel]), ("p", "mm", p2[sel] * 3),
               ("Qsi", "W/m^2", qsi[sel]), ("Qli", "W/m^2", qli[sel])], T[sel])
    mods = [BASIN, GLOBAL, OBS, M["annan1"], M["longVt2"], M["walmsley"], "CanopyClearing#3 CRHM 04/05/19",
            M["netall"], M["pbsm"], M["ebsm"]] + TAIL + [M["albedo"]]
    disp = _display(mods)
    c7 = work / "C7_stress_canopy3_3hourly.prj"
    minimal_project(c7, n, [h3, d_obs], ("1973 1 1", "1975 1 1"), mods, _stress(), _with_forced(disp, "evap"))
    cases.append(ForcedCase("C7_stress_canopy3_3hourly", c7, [EVAP_C], _compare_list(disp) + SNOW_CMP,
                            "As C5 at 3-hourly (Freq=8): canopy unloading coefficient uses integer 4032/Freq."))

    # C8 - daily obs#1 with Annandale#0 (declared observations) and albedo/intcp
    nday = len(T) // 24
    dd = np.floor(T[0]) + np.arange(nday, dtype=float)
    day = lambda x: x[:nday * 24].reshape(nday, 24, -1)  # noqa: E731
    d1 = work / "C_daily_tmaxmin.obs"
    write_obs(d1, "Derived daily record with t_max/t_min (CRHM-Python verification)",
              [("t", "C", day(t3).mean(axis=1)), ("t_max", "C", day(t3).max(axis=1)),
               ("t_min", "C", day(t3).min(axis=1)), ("rh", "%", day(rh3).mean(axis=1)),
               ("u", "m/s", day(u2).mean(axis=1)), ("ppt", "mm", dppt[:nday])], dd, decimal=True)
    mods = [BASIN, GLOBAL, "obs#1 CRHM 04/17/18", M["annan0"], M["walmsley"], M["intcp"], M["netall"], M["pbsm"],
            M["ebsm"]] + TAIL + [M["albedo"]]
    disp = _display(mods)
    c8 = work / "C8_daily_annandale0_albedo.prj"
    minimal_project(c8, n, [d1], ("1973 1 1", "1975 12 31"), mods, _stress(), _with_forced(disp))
    cases.append(ForcedCase("C8_daily_annandale0_albedo", c8, [], _compare_list(disp) + SNOW_CMP,
                            "Daily (Freq=1) obs#1, Annandale#0 (declared observations QsiA/QsiD/QsiS), intcp, netall, "
                            "pbsm, ebsm (daily branch), albedo; no forced input."))

    # C9 - upstream Brandon parameters (58 HRUs), its own module chain minus macros
    br = proj / "Brandon_all_wetland_hru_0_pct.prj"
    mods = [BASIN, GLOBAL, OBS, M["annan1"], M["walmsley"], M["longVt2"], "CanopyClearing#3 CRHM 04/05/19",
            M["netall"], "ebsm#1 CRHM 01/18/16", "pbsm#1 CRHM 11/20/17", "evap_Resist#1 CRHM 06/09/20",
            "PrairieInfiltration CRHM 03/31/20", "Soil CRHM 02/01/21", "Volumetric CRHM 03/15/21",
            "Netroute_M_D CRHM 10/26/18", M["albedo"]]
    disp = _display(mods)
    c9 = work / "C9_brandon_canopy3.prj"
    derive_project(br, c9, [proj / "Brandon_hourly_t_u_rh_1960-2006.obs", proj / "Brandon_daily_ppt_1960-2006.obs"],
                   mods, _with_forced(disp, "evap_Resist"), dates=("1960 1 1", "1962 1 1"))
    cases.append(ForcedCase("C9_brandon_canopy3", c9, [EVAP_C], _compare_list(disp) + SNOW_CMP,
                            "Upstream Brandon parameters (58 HRUs, 1960-1961) with its Annandale#1, walmsley_wind, "
                            "longVt#2, CanopyClearing#3, netall, ebsm#1, pbsm#1 chain; albedo placed last. pbsm#1 "
                            "rewrites the shared inhibit_evap read by CanopyClearing (computed in Python since v1.40). "
                            "hru_evap (evap_Resist, not translated) is still forced."))
    return cases
