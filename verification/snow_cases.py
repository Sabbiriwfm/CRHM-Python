"""Verification cases for the v1.40 snow modules.

Translated and verified here: ``NO_pbsm``, ``pbsm`` (#0-#3), ``ebsm`` (#0-#3),
``SnobalCRHM`` (#0-#3, with ``ClassSnobalBase``), ``pbsmSnobal`` (#0-#3),
``WQ_pbsm`` and ``WQ_pbsmSnobal`` (#0-#3), plus ``basin``.

Every case is a CRHM project run by a 17-digit C++ engine (historical
72c845a9 and modern a41bf5af).  Cases whose ``forced`` list is empty run the
Python engine with no input from C++ at all (``run_python``); the only forced
input left anywhere is ``hru_evap`` for ``CanopyClearing`` (evaporation
modules are not translated yet).

Layered solute variables (``SWE_conc``, ``cumSno_mWQ``... 7 substances) cannot
be written by the command-line engine (it crashes with a segmentation fault
when one is listed for output); they are compared through an instrumented
copy of the historical engine that prints them at the end of each WQ module
run (``build_reference.sh`` documents the one-line ``fprintf`` added).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Sequence, Tuple

import numpy as np

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from canopy_cases import CANOPY_PARAMS, OTHER_PARAMS, SOUTH_LAT  # noqa: E402
from cases import RAD_LONGVT, RAD_NETALL, UPSTREAM_PROJECTS, minimal_project  # noqa: E402
from crhmpy.core.observations import read_obs  # noqa: E402
from crhmpy.modules.snobal import PbsmSnobal, SnobalCRHM  # noqa: E402
from crhmpy.modules.snow import Ebsm, NoPbsm, Pbsm  # noqa: E402
from crhmpy.modules.wq_snow import WQPbsm, WQPbsmSnobal  # noqa: E402
from obs_cases import BASIN, GLOBAL, OBS, OBS_VARS, _daily_ppt, _stations, _stress_params, write_obs  # noqa: E402
from reference import derive_project  # noqa: E402

M = dict(calcsun="calcsun CRHM 10/01/13", calcsun1="calcsun#1 CRHM 10/01/13", longVt="longVt CRHM 04/04/22",
         longVt2="longVt#2 CRHM 04/04/22", annan1="Annandale#1 CRHM 07/14/11", intcp="intcp CRHM 02/24/15",
         walmsley="walmsley_wind CRHM 07/30/08", albedo="albedo CRHM 08/11/11", netall="netall CRHM 03/22/16",
         evap="evap CRHM 09/26/13")


def pbsm_mod(v):
    return f"pbsm{'#%d' % v if v else ''} CRHM 11/20/17"


def ebsm_mod(v):
    return f"ebsm{'#%d' % v if v else ''} CRHM 01/18/16"


def snobal_mod(v):
    return f"SnobalCRHM{'#%d' % v if v else ''} CRHM 11/21/16"


def pbsmsnobal_mod(v):
    return f"pbsmSnobal{'#%d' % v if v else ''} CRHM 01/05/17"


def wq_mod(name, v):
    return f"{name}{'#%d' % v if v else ''} CRHM {'01/21/19' if name == 'WQ_pbsm' else '04/26/19'}"


# outputs compared for each module: (variables, basin variables)
SNOBAL_VARS = [s for s in SnobalCRHM.outputs]
OUTS = {
    "obs": (list(OBS_VARS), []),
    "longVt": (RAD_LONGVT, []),
    "netall": (RAD_NETALL, []),
    "intcp": ("net_rain net_snow net_p".split(), []),
    "albedo": ("Albedo meltflag winter net_snowD newsnowcnt".split(), []),
    "NO_pbsm": (list(NoPbsm.outputs), []),
    "pbsm": (list(Pbsm.outputs), list(Pbsm.basin_outputs)),
    "ebsm": (list(Ebsm.outputs), []),
    "SnobalCRHM": (SNOBAL_VARS, []),
    "pbsmSnobal": (list(PbsmSnobal.outputs), list(PbsmSnobal.basin_outputs)),
    "WQ_pbsm": (list(WQPbsm.hydro), list(WQPbsm.basin)),
    "WQ_pbsmSnobal": (list(WQPbsmSnobal.hydro), list(WQPbsmSnobal.basin)),
    "CanopyClearing": ("Qsisn_Var Qlisn_Var Qnsn_Var net_snow net_rain net_p Snow_load SUnload".split(), []),
    "walmsley_wind": (["hru_Uadjust"], []),
    "Annandale": ("hru_SunAct QsiS_Var".split(), []),
}
NOT_COMPARED = {"BasinSnowGain_mWQ"}    # upstream reads past the end of an array


@dataclass
class SnowCase:
    name: str
    prj: Path
    compare: List[str]
    forced: List[tuple] = field(default_factory=list)   # (variable, lag, before module)
    notes: str = ""
    wq_dump: bool = False                  # compare solute layers with the instrumented engine
    budgets: Tuple[str, ...] = ()          # mass-balance checks to report


def _display(mods: Sequence[str]):
    disp, seen = [], set()
    for spec in mods:
        base = spec.split()[0].partition("#")[0]
        vs, bs = OUTS.get(base, ([], []))
        for v in vs:
            if v not in seen:
                seen.add(v)
                disp.append((base, v))
        for v in bs:
            if v not in seen:
                seen.add(v)
                disp.append((base, v, 1))
    return disp


def _write(prj: Path, nhru: int, obs, dates, mods, pars, extra_disp=()):
    disp = _display(mods) + list(extra_disp)
    present = {m.split()[0].partition("#")[0] for m in mods} | {"Shared"}
    pars = [x for x in pars if x[0] in present]
    minimal_project(prj, nhru, obs, dates, mods, pars, [])
    txt = prj.read_text().split("Display_Variable:")[0]
    idx = " ".join(str(i) for i in range(1, nhru + 1))
    lines = [f"{d[0]} {d[1]} " + (idx if len(d) == 2 else "1") for d in disp]
    prj.write_text(txt + "Display_Variable:\n######\n" + "\n".join(lines) + "\n######\n")
    return [d[1] for d in disp if d[1] not in NOT_COMPARED]


N = 12
# blowing snow / snowmelt stress parameters (12 HRUs).  distrib: groups end at a
# negative value or at the last HRU; positive values fill, 0 passes on.
SNOW_PARAMS = [
    ("Shared", "fetch", [300, 500, 1000, 1500, 3000, 800, 10000, 600, 2000, 1000, 400, 5000]),
    ("Shared", "Ht", [0.05, 0.1, 0.3, 0.6, 1.0, 0.2, 0.15, 2.0, 0.4, 0.1, 0.8, 1.5]),
    ("Shared", "distrib", [0.5, 1.0, 0.0, 2.0, -1.0, 0.0, 1.0, 0.5, -0.5, 3.0, 0.0, 1.0]),
    ("Shared", "N_S", [320, 100, 500, 1, 250, 320, 50, 400, 320, 200, 320, 450]),
    ("Shared", "A_S", [0.003, 0.001, 0.01, 0.0, 0.005, 0.003, 0.02, 0.002, 0.003, 0.004, 0.0, 0.006]),
    ("Shared", "inhibit_bs", [0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0]),
    ("Shared", "inhibit_subl", [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1, 0]),
    ("Shared", "hru_area", [1.0, 2.5, 0.7, 4.0, 1.2, 3.3, 0.5, 2.0, 1.8, 0.9, 6.0, 1.1]),
    ("Shared", "basin_area", [30.0]),            # basin module makes it sum(hru_area) = 25.0
]
V23 = [("u_D", [1.0, 1.2, 0.8, 2.0, 0.5, 1.0, 1.5, 1.1, 0.9, 1.3, 1.0, 0.7]),
       ("Drift_offset", [0.0, 0.5, 0.0, 2.0, 0.0, 10.0, 0.0, 0.0, 1.0, 0.0, 0.0, 3.0]),
       ("Drift_slope", [1.0, 1.2, 0.5, 2.0, 1.0, 0.8, 1.0, 1.5, 1.0, 0.6, 1.0, 1.1]),
       ("Subl_offset", [0.0, 0.0, 0.1, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.2]),
       ("Subl_slope", [1.0, 0.7, 1.0, 1.4, 1.0, 2.0, 1.0, 0.5, 1.0, 1.0, 1.2, 1.0])]
EBSM_PARAMS = [("ebsm", "delay_melt", [0, 0, 60, 0, 90, 0, 0, 120, 0, 0, 30, 0]),
               ("ebsm", "Qe_subl_from_SWE", [0, 1, 0, 1, 0, 0, 1, 0, 1, 0, 0, 1])]
EBSM_V0 = [("ebsm", "tfactor", [0.0, 0.0, 1.5, 0.0, 3.0, 0.0, 0.0, 0.5, 0.0, 0.0, 2.0, 0.0]),
           ("ebsm", "nfactor", [0.0, 0.0, 0.0, 0.5, 0.0, 1.0, 0.0, 0.0, 0.3, 0.0, 0.0, 0.0]),
           ("ebsm", "Use_QnD", [0, 0, 0, 1, 0, 1, 0, 0, 1, 0, 0, 0])]
SNOBAL_PARAMS = [
    ("SnobalCRHM", "z_u", [2.0, 10.0, 1.0, 3.0, 2.0, 5.0, 2.0, 1.5, 10.0, 2.0, 4.0, 2.0]),
    ("SnobalCRHM", "z_T", [2.0, 2.0, 1.0, 1.5, 3.0, 2.0, 2.0, 1.5, 2.0, 0.5, 2.0, 2.0]),
    ("SnobalCRHM", "z_0", [0.001, 0.01, 0.0001, 0.005, 0.001, 0.05, 0.001, 0.002, 0.01, 0.001, 0.1, 0.001]),
    ("SnobalCRHM", "z_g", [0.1, 0.1, 0.5, 0.2, 1.0, 0.1, 0.3, 0.1, 0.1, 0.25, 0.1, 0.1]),
    ("SnobalCRHM", "max_z_s_0", [0.1, 0.05, 0.2, 0.1, 0.35, 0.1, 0.08, 0.1, 0.15, 0.1, 0.1, 0.25]),
    ("SnobalCRHM", "max_h2o_vol", [0.0001, 0.01, 0.05, 0.0001, 0.1, 0.2, 0.0001, 0.03, 0.0001, 0.01, 0.0001, 0.08]),
    ("SnobalCRHM", "hru_rho_snow", [100, 50, 250, 100, 80, 150, 100, 300, 100, 120, 100, 200]),
    ("SnobalCRHM", "hru_T_g", [-4, -2, 0, -10, -4, 2, -4, -1, -6, -4, 1, -4]),
    ("SnobalCRHM", "hru_F_g", [0, 5, 0, -3, 0, 10, 0, 0, 2, 0, 0, -1]),
    ("SnobalCRHM", "T_g_or_G_flux", [0, 1, 0, 0, 0, 1, 0, 0, 1, 0, 0, 0]),
    ("SnobalCRHM", "rain_soil_snow", [0, 0, 1, 0, 1, 0, 0, 1, 0, 0, 1, 0]),
    ("SnobalCRHM", "relative_hts", [0, 1, 0, 1, 0, 0, 1, 0, 0, 1, 0, 0]),
    ("SnobalCRHM", "KT_sand", [0.08, 0.5, 0.08, 2.2, 0.08, 1.0, 0.08, 0.08, 0.3, 0.08, 0.08, 3.0]),
]


def _stress(extra=(), clim=False):
    pars = [x for x in _stress_params(clim) if x[1] not in ("hru_lat", "hru_area", "basin_area")]
    pars.append(("Shared", "hru_lat", SOUTH_LAT))
    pars += [("CanopyClearing", k, v) for k, v in CANOPY_PARAMS.items() if k != "Ht"]   # used only with CanopyClearing
    pars += [x for x in OTHER_PARAMS]
    pars += SNOW_PARAMS
    return pars + list(extra)


def _module_params(module, items):
    return [(module, k, v) for k, v in items]


def build_snow_cases(upstream_root: Path, work: Path) -> List[SnowCase]:
    work.mkdir(parents=True, exist_ok=True)
    proj = Path(upstream_root) / UPSTREAM_PROJECTS
    bl_prj, bl_obs = proj / "badlake.prj", proj / "badlake.obs"
    cases: List[SnowCase] = []

    # ---------------- S1/S2: upstream Bad Lake, fully independent chains
    mods = [BASIN, GLOBAL, OBS, M["calcsun"], M["intcp"], pbsm_mod(0), M["albedo"], ebsm_mod(0), M["netall"]]
    p = work / "S1_badlake_pbsm_ebsm.prj"
    derive_project(bl_prj, p, [bl_obs], mods, _display(mods))
    cases.append(SnowCase("S1_badlake_pbsm_ebsm", p, [d[1] for d in _display(mods)],
                          notes="Upstream Bad Lake project (3 HRUs, 1973-1975 hourly): obs, calcsun, intcp, pbsm, "
                                "albedo, ebsm, netall with no forced input.", budgets=("pbsm", "drift")))
    mods = [BASIN, GLOBAL, OBS, M["calcsun"], M["longVt"], M["intcp"], pbsmsnobal_mod(0), M["albedo"],
            snobal_mod(2), M["netall"]]
    p = work / "S2_badlake_snobal2.prj"
    derive_project(bl_prj, p, [bl_obs], mods, _display(mods))
    cases.append(SnowCase("S2_badlake_snobal2", p, [d[1] for d in _display(mods)],
                          notes="Upstream Bad Lake: obs, calcsun, longVt, intcp, pbsmSnobal, albedo, SnobalCRHM#2 "
                                "(Qsi observation + QliVt_Var), netall; no forced input.",
                          budgets=("snobal", "drift")))

    # ---------------- derived 12-HRU forcing (multi-station)
    bl = read_obs(bl_obs)
    T, t3, rh3, u2, p2, qsi, ppt = _stations(bl)
    hour = np.round((T - np.floor(T)) * 24) % 24
    qli = 0.78 * 5.67e-8 * (t3[:, :1] + 273.15) ** 4 + 15.0 * (rh3[:, :1] / 100.0)
    qnsn = 0.25 * np.asarray(qsi).reshape(len(T), -1)[:, :1] - 35.0 + 3.0 * np.cos(2 * np.pi * hour[:, None] / 24.0)
    day_mean = np.repeat(qnsn[: len(T) // 24 * 24].reshape(-1, 24).mean(axis=1), 24)
    qnd = np.concatenate([day_mean, np.full(len(T) - day_mean.size, day_mean[-1])])[:, None] * 0.0864
    tg = np.clip(t3[:, :1] * 0.2 - 2.0, -15.0, 3.0)
    h_obs = work / "S_stations_hourly.obs"
    write_obs(h_obs, "Derived multi-station hourly record with Qli, Qnsn, QnD (CRHM-Python verification)",
              [("t", "C", t3), ("rh", "%", rh3), ("u", "m/s", u2), ("p", "mm", p2), ("Qsi", "W/m^2", qsi),
               ("Qli", "W/m^2", qli), ("Qnsn", "W/m^2", qnsn), ("QnD", "MJ/m^2*d", qnd)], T)
    tg_obs = work / "S_ground_hourly.obs"
    write_obs(tg_obs, "Derived ground temperature (CRHM-Python verification)", [("T_g", "C", tg)], T)
    dT, dppt = _daily_ppt(T, ppt, 24)
    d_obs = work / "S_stations_daily_ppt.obs"
    write_obs(d_obs, "Derived two-station daily ppt (CRHM-Python verification)", [("ppt", "mm", dppt)], dT)
    obs_h = [h_obs, d_obs]
    dates = ("1973 1 1", "1975 1 1")

    def add(name, mods, pars, notes, forced=(), obs=obs_h, d=dates, budgets=(), wq=False, extra=()):
        prj = work / f"{name}.prj"
        comp = _write(prj, N, obs, d, mods, pars, extra)
        cases.append(SnowCase(name, prj, comp, list(forced), notes, wq, budgets))

    # S3-S6: pbsm variations x ebsm variations
    add("S3_stress_pbsm0_ebsm0",
        [BASIN, GLOBAL, OBS, M["calcsun1"], M["intcp"], pbsm_mod(0), M["albedo"], ebsm_mod(0), M["netall"]],
        _stress(EBSM_PARAMS + EBSM_V0),
        "12 HRUs, 2 years hourly, both hemispheres; pbsm#0 (hru_u) with fill/pass/end-of-group distrib, "
        "inhibit_bs/inhibit_subl, N_S 1-500, A_S 0-0.02; ebsm#0 with tfactor, nfactor + QnD, Use_QnD, delay_melt, "
        "Qe_subl_from_SWE; basin_area 30 replaced by sum(hru_area) = 25 (basin module).",
        budgets=("pbsm", "drift"))
    add("S4_stress_pbsm1_ebsm2",
        [BASIN, GLOBAL, OBS, M["calcsun1"], M["walmsley"], M["intcp"], pbsm_mod(1), M["albedo"], ebsm_mod(2),
         M["netall"]], _stress(EBSM_PARAMS),
        "pbsm#1 (hru_Uadjust from walmsley_wind) and ebsm#2 (Qnsn observation).", budgets=("pbsm", "drift"))
    add("S5_stress_pbsm2_ebsm3", [BASIN, GLOBAL, OBS, M["calcsun1"], M["intcp"], pbsm_mod(2), M["albedo"],
                                  ebsm_mod(3), M["netall"]],
        _stress(EBSM_PARAMS + _module_params("pbsm", V23)),
        "pbsm#2 (daily-wind regression u_D, Drift/Subl offset and slope) and ebsm#3 (QnD observation).",
        budgets=("pbsm", "drift"))
    add("S6_stress_nopbsm_ebsm0", [BASIN, GLOBAL, OBS, M["calcsun1"], M["intcp"], "NO_pbsm CRHM 11/20/17",
                                   M["albedo"], ebsm_mod(0), M["netall"]],
        _stress(EBSM_PARAMS + EBSM_V0), "NO_pbsm (accumulation only) with ebsm#0.")

    # S7: 3-hourly pbsm#3 (walmsley + regression) + ebsm#0
    sel = np.arange(2, len(T), 3)
    h3 = work / "S_stations_3hourly.obs"
    write_obs(h3, "Derived 3-hourly multi-station record (CRHM-Python verification)",
              [("t", "C", t3[sel]), ("rh", "%", rh3[sel]), ("u", "m/s", u2[sel]), ("p", "mm", p2[sel] * 3),
               ("Qsi", "W/m^2", qsi[sel]), ("Qli", "W/m^2", qli[sel]), ("Qnsn", "W/m^2", qnsn[sel]),
               ("QnD", "MJ/m^2*d", qnd[sel])], T[sel])
    add("S7_stress_pbsm3_ebsm0_3hourly", [BASIN, GLOBAL, OBS, M["calcsun1"], M["walmsley"], M["intcp"],
                                          pbsm_mod(3), M["albedo"], ebsm_mod(0), M["netall"]],
        _stress(EBSM_PARAMS + EBSM_V0 + _module_params("pbsm", V23)),
        "3-hourly (Freq = 8): pbsm#3 and ebsm#0.", obs=[h3, d_obs], budgets=("pbsm", "drift"))

    # S8-S10: Snobal variations with pbsmSnobal variations
    add("S8_stress_snobal0_pbsmsnobal1",
        [BASIN, GLOBAL, OBS, M["calcsun1"], M["walmsley"], M["intcp"], pbsmsnobal_mod(1), M["albedo"],
         snobal_mod(0), M["netall"]], _stress(SNOBAL_PARAMS),
        "SnobalCRHM#0 (Qsi and Qli observations, T_g observation) with pbsmSnobal#1 (walmsley_wind); "
        "relative_hts, T_g_or_G_flux, rain_soil_snow, z_u/z_T/z_0/z_g, max_z_s_0, max_h2o_vol, rho of new snow "
        "varied per HRU.", obs=obs_h + [tg_obs], budgets=("snobal", "drift"))
    add("S9_stress_snobal2_pbsmsnobal2",
        [BASIN, GLOBAL, OBS, M["calcsun1"], M["longVt"], M["intcp"], pbsmsnobal_mod(2), M["albedo"],
         snobal_mod(2), M["netall"]], _stress(SNOBAL_PARAMS + _module_params("pbsmSnobal", V23)),
        "SnobalCRHM#2 (Qsi observation + QliVt_Var from longVt) with pbsmSnobal#2 (daily-wind regression); "
        "ground temperature from hru_T_g.", budgets=("snobal", "drift"))
    add("S10_stress_snobal3_pbsmsnobal3_3hourly",
        [BASIN, GLOBAL, OBS, M["annan1"], M["longVt2"], M["walmsley"], M["intcp"], pbsmsnobal_mod(3),
         M["albedo"], snobal_mod(3), M["netall"]], _stress(SNOBAL_PARAMS + _module_params("pbsmSnobal", V23)),
        "3-hourly: SnobalCRHM#3 (QsiS_Var from Annandale#1, QliVt_Var from longVt#2), pbsmSnobal#3.",
        obs=[h3, d_obs], budgets=("snobal", "drift"))
    # S11: canopy + Snobal#1; hru_evap still forced
    add("S11_stress_canopy0_snobal1",
        [BASIN, GLOBAL, OBS, M["calcsun1"], M["longVt"], M["walmsley"], "CanopyClearing CRHM 04/05/19",
         pbsmsnobal_mod(0), M["albedo"], snobal_mod(1), M["netall"], M["evap"]],
        _stress(SNOBAL_PARAMS + [("CanopyClearing", "Ht", CANOPY_PARAMS["Ht"])]),
        "CanopyClearing#0 -> SnobalCRHM#1 (Qsisn_Var, Qlisn_Var under the canopy) with pbsmSnobal#0. "
        "NOT fully independent: hru_evap (evap module, not translated) is forced from the C++ run.",
        forced=[("hru_evap", 1, "CanopyClearing")], extra=[("evap", "hru_evap")], budgets=("snobal",))

    # S12/S13: water-quality blowing snow (7 substances), Bad Lake 3 HRUs
    lay = lambda base: ["\n".join(" ".join(f"{base * (s + 1) + 0.01 * h:.4f}" for h in range(3))  # noqa: E731
                                  for s in range(7))]
    wq_pars = [("Shared", "hru_lat", [51.0] * 3), ("Shared", "basin_area", [6.0]),
               ("Shared", "hru_area", [1.0, 2.0, 3.0]), ("Shared", "distrib", [0.5, -0.3, 1.0]),
               ("Shared", "Ht", [0.1, 0.3, 1.5]), ("Shared", "fetch", [500, 1500, 3000])]
    for name, mods, extra in [
        ("S12_badlake_wq_pbsm", [BASIN, GLOBAL, OBS, M["calcsun"], M["intcp"], wq_mod("WQ_pbsm", 0),
                                 M["albedo"], ebsm_mod(0), M["netall"]],
         [("WQ_pbsm", "atmos_mWQ", lay(0.1))]),
        ("S13_badlake_wq_pbsmsnobal", [BASIN, GLOBAL, OBS, M["calcsun"], M["longVt"], M["intcp"],
                                       wq_mod("WQ_pbsmSnobal", 0), M["albedo"], snobal_mod(2), M["netall"]],
         [("WQ_pbsmSnobal", "atmos_mWQ", lay(0.1)), ("WQ_pbsmSnobal", "snow_conc", lay(0.5))])]:
        prj = work / f"{name}.prj"
        comp = _write(prj, 3, [bl_obs], dates, mods, wq_pars + extra)
        cases.append(SnowCase(name, prj, comp, [], "Bad Lake forcing, 3 HRUs (areas 1, 2, 3; drift groups "
                              "with positive and negative distrib), 7 substances with per-HRU, per-substance "
                              "atmospheric deposition" + (" and snowfall concentration" if "Snobal" in name else "")
                              + "; solute layers compared through the instrumented engine.", wq_dump=True,
                              budgets=("snobal",) if "snobal" in name.lower() else ()))
    return cases
