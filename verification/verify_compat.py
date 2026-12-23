"""Verify the ``compat="modern"`` mode against the modern upstream engine.

The historical engine (72c845a9) is the CRHM-Python reference.  Modern
crhmcode (a41bf5af) changed some module algorithms (obs catch correction and
mixed-phase partitioning, CanopyClearing ``Mpm`` and unloading); CRHM-Python
keeps both, selected with ``compat=``.  This script runs the same verification
cases through the modern 17-digit engine and compares them with
``compat="modern"``.  It also adds one case that only the modern engine
supports (``catchadjust = 4``, Kochendorfer), and records how far the
historical and modern C++ engines differ from each other on every case.

Usage:
    python verification/verify_compat.py --upstream <historical crhmcode root> \\
        --modern-exe <modern 17-digit crhm> --historical-exe <historical 17-digit crhm> \\
        --work <dir> [--only NAME ...]
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from crhmpy.engine import run_forced, run_python  # noqa: E402
from canopy_cases import build_canopy_cases, forced_inputs  # noqa: E402
from obs_cases import OBS_VARS, _stress_params, build_obs_cases  # noqa: E402
from reference import read_output, run_reference  # noqa: E402
from verify_obs import TOL_ABS, TOL_REL, compare, passed  # noqa: E402

OBS_SET = ("O1_badlake_hourly", "O2_brandon_two_files", "O3_smithcreek_decimal_two_files",
           "O4_stations_hourly", "O5_stations_hourly_climate", "O6_stations_3hourly_climate",
           "O7_daily_obs1", "O8_rain_snow_obs2")
CANOPY_SET = ("C1_badlake_intcp_albedo_netall", "C2_stress_canopy0", "C3_stress_canopy1",
              "C4_stress_canopy2", "C5_stress_canopy3", "C6_stress_canopy4",
              "C7_stress_canopy3_3hourly", "C8_daily_annandale0_albedo", "C9_brandon_canopy3")


class _Case:
    def __init__(self, name, prj, compare, forced=None, notes=""):
        # forced is None: fully translated project (run_python); a list (possibly empty): run_forced,
        # which skips untranslated modules that write nothing the translated ones read
        self.name, self.prj, self.compare, self.notes = name, prj, compare, notes
        self.forced = None if forced is None else list(forced)


def build_compat_cases(upstream: Path, work: Path):
    cases = []
    for c in build_obs_cases(upstream, work):
        if c.name in OBS_SET:
            cases.append(_Case(c.name, c.prj, c.compare, notes=c.notes))
    for c in build_canopy_cases(upstream, work):
        if c.name in CANOPY_SET:
            cases.append(_Case(c.name, c.prj, c.compare, c.forced, c.notes))
    # modern-only: catchadjust 4 (Kochendorfer) next to 0..3
    o4 = work / "O4_stations_hourly.prj"
    pars = []
    for mod, nm, vals in _stress_params(False):
        if nm == "catchadjust":
            vals = [0, 1, 2, 3, 4, 4, 2, 3, 4, 1, 4, 3]
        pars.append((mod, nm, vals))
    m1 = work / "M1_catch_kochendorfer.prj"
    _derive_from(o4, m1, pars)
    cases.append(_Case("M1_catch_kochendorfer", m1, OBS_VARS,
                       notes="Modern-only: O4 inputs with catchadjust = 4 (Kochendorfer) on five HRUs."))
    return cases


def _derive_from(src: Path, dst: Path, pars):
    """Copy a minimal project, replacing the obs catchadjust parameter values."""
    lines = src.read_text().splitlines()
    out, i = [], 0
    vals = {nm: v for _, nm, v in pars}
    while i < len(lines):
        ln = lines[i]
        tok = ln.split()
        if len(tok) >= 2 and tok[0] == "obs" and tok[1] == "catchadjust":
            out.append(ln)
            out.append(" ".join(str(v) for v in vals["catchadjust"]))
            i += 1
            while i < len(lines) and lines[i].strip() and (lines[i].strip()[0].isdigit()
                                                            or lines[i].strip()[0] in "-."):
                i += 1
            continue
        out.append(ln)
        i += 1
    dst.write_text("\n".join(out) + "\n")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--upstream", required=True, type=Path)
    ap.add_argument("--modern-exe", required=True, type=Path)
    ap.add_argument("--historical-exe", type=Path)
    ap.add_argument("--work", required=True, type=Path)
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args(argv)
    a.work.mkdir(parents=True, exist_ok=True)
    js = a.work / "compat_verification.json"
    results = json.loads(js.read_text()) if (a.only and js.exists()) else {}
    ok_all = True
    for case in build_compat_cases(a.upstream, a.work):
        if a.only and case.name not in a.only:
            continue
        out = a.work / (case.name + "_modern.txt")
        run_reference(a.modern_exe, case.prj, out)
        times, ref, _ = read_output(out)
        t0 = time.time()
        if case.forced is not None:
            df = run_forced(case.prj, forced_inputs(case.forced, ref), compat="modern")
        else:
            df = run_python(case.prj, compat="modern")
        t_py = time.time() - t0
        if list(df["time"]) != times:
            raise AssertionError(f"{case.name}: time axis differs")
        stats = compare(ref, df, case.compare)
        ok = passed(stats)
        ok_all &= ok
        # how far apart are the two C++ engines on this case?
        hist = None
        if a.historical_exe and not case.name.startswith("M"):
            hout = a.work / (case.name + "_historical.txt")
            run_reference(a.historical_exe, case.prj, hout)
            _, href, _ = read_output(hout)
            hist = {}
            for k in case.compare:
                d = np.abs(href[k] - ref[k])
                d = d[np.isfinite(d)]
                if d.size and d.max() > 0:
                    hist[k] = float(d.max())
        nh = next(iter(ref.values())).shape[1]
        results[case.name] = dict(notes=case.notes, steps=len(times), nhru=nh, forced=[list(f) for f in (case.forced or [])],
                                  values=int(sum(s["n"] for s in stats.values())), passed=ok,
                                  seconds_python=round(t_py, 2), variables=stats,
                                  historical_vs_modern_max_abs=hist)
        worst = max(stats.items(), key=lambda kv: kv[1]["max_rel"])
        dif = "" if hist is None else (f"; historical C++ differs in {len(hist)} vars" if hist else
                                       "; historical C++ identical")
        print(f"{case.name}: {'PASS' if ok else 'FAIL'} (modern, {len(times)} x {nh}, worst {worst[0]} "
              f"rel {worst[1]['max_rel']:.2e}{dif})", flush=True)
        if not ok:
            for k, s in stats.items():
                if not (s["max_rel"] <= TOL_REL or s["max_abs"] <= TOL_ABS):
                    print(f"   {k:18s} max_abs={s['max_abs']:.3e} max_rel={s['max_rel']:.3e} "
                          f"identical={100 * s['exact']:.2f}%")
        js.write_text(json.dumps(results, indent=2))
    print("ALL PASS" if ok_all else "FAILURES PRESENT")
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
