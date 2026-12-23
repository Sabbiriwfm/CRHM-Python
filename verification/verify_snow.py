"""Run the v1.40 snow verification cases against a C++ reference engine.

Usage:
    python verification/verify_snow.py --upstream <crhmcode checkout> --exe <17-digit crhm> \\
        --compat historical|modern --work <dir> [--dump-exe <instrumented historical crhm>] [--only NAME ...]

For every case: the C++ engine runs the project; the Python engine runs it
with ``run_python`` (or ``run_forced`` when the case lists forced inputs);
every displayed variable is compared value by value.  Mass-balance residuals
are computed with the same formula from the C++ and the Python output.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import crhmpy.engine as engine  # noqa: E402
from canopy_cases import forced_inputs  # noqa: E402
from crhmpy.engine import run_forced, run_python  # noqa: E402
from crhmpy.modules.wq_snow import NSUB, WQPbsm, WQPbsmSnobal  # noqa: E402
from reference import read_output, run_reference  # noqa: E402
from snow_cases import build_snow_cases  # noqa: E402
from verify_obs import TOL_ABS, TOL_REL, compare, passed  # noqa: E402

WQ_DUMP = {"WQ_pbsm": list(WQPbsm.lay_n) + ["BasinSnowLoss_mWQ", "cumBasinSnowLoss_mWQ", "cumBasinSnowGain_mWQ"],
           "WQ_pbsmSnobal": list(WQPbsmSnobal.lay_n) + ["BasinSnowLoss_mWQ", "cumBasinSnowLoss_mWQ",
                                                        "cumBasinSnowGain_mWQ"]}


def _col(out, k):
    """(T, nhru) array from a C++ output dict or a Python DataFrame."""
    if isinstance(out, dict):
        return out[k]
    cols = sorted([c for c in out.columns if c.startswith(k + "(")], key=lambda c: int(c[len(k) + 1:-1]))
    return out[cols].to_numpy()


def budgets(kind, out, hb):
    """Mass-balance residuals (mm) at every step; the same formula is applied to C++ and Python output."""
    r = {}
    if kind == "drift":
        drift_out = "cumDrift"
        if isinstance(out, dict) and "cumDrift" not in out:
            return r
        res = (_col(out, drift_out) @ hb + _col(out, "cumBasinSnowGain")[:, 0]
               - _col(out, "cumDriftIn") @ hb - _col(out, "cumBasinSnowLoss")[:, 0])
        r["basin_drift"] = res
    elif kind == "pbsm":
        # pbsm (+ ebsm): SWE + LW_ebsm = cumSno + cumDriftIn - cumDrift - cumSubl - cumsnowmelt - cumQe_subl
        has = lambda k: (k in out) if isinstance(out, dict) else any(c.startswith(k + "(") for c in out.columns)  # noqa: E731
        res = (_col(out, "SWE") - _col(out, "cumSno") - _col(out, "cumDriftIn") + _col(out, "cumDrift")
               + _col(out, "cumSubl"))
        if has("cumsnowmelt"):
            res = res + _col(out, "LW_ebsm") + _col(out, "cumsnowmelt") + _col(out, "cumQe_subl")
        r["swe_balance"] = res
    elif kind == "snobal":
        # SnobalCRHM: SWE + snow_store = m_precip_cum + m_drift_cum - m_subl_cum + E_s_cum - cumsnowmelt
        # (snowfall without snow cover waits in snow_store; it is counted in m_precip_cum when it falls)
        res = (_col(out, "SWE") + _col(out, "snow_store")
               - (_col(out, "m_precip_cum") + _col(out, "m_drift_cum") - _col(out, "m_subl_cum")
                  + _col(out, "E_s_cum") - _col(out, "cumsnowmelt")))
        r["snobal_mass"] = res
    return r


def budget_summary(rc, rp, ref):
    """Residual statistics; relative to the largest cumulative input where one is known."""
    scale = None
    for k in ("m_precip_cum", "cumSno"):
        if k in ref:
            scale = float(np.nanmax(np.abs(ref[k][-1])))
            break
    d = dict(cxx_max_abs=float(np.nanmax(np.abs(rc))), cxx_final=np.asarray(rc[-1]).tolist())
    if scale:
        d["cxx_max_abs_over_input"] = d["cxx_max_abs"] / scale
    if rp is not None:
        d["python_minus_cxx"] = float(np.nanmax(np.abs(rp - rc)))
    return d


def wq_dump_compare(dump_exe, prj, work):
    """Compare the 7-substance layers printed by the instrumented engine with Python."""
    env = dict(os.environ, WQDUMP="1", TZ="UTC")
    r = subprocess.run([str(dump_exe), str(prj), "-o", str(work / (prj.stem + "_dump.txt"))], cwd=prj.parent,
                       capture_output=True, text=True, env=env)
    C = {}
    for ln in r.stderr.splitlines():
        if ln.startswith("WQ "):
            a = ln.split()
            C[(int(a[1]), int(a[2]), int(a[3]))] = [float(x) for x in a[4:]]
    ctx, mods = engine.last_run
    cls = next(m for m in mods if m.name in WQ_DUMP)
    return C, cls.name


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--upstream", required=True, type=Path)
    ap.add_argument("--exe", required=True, type=Path)
    ap.add_argument("--compat", default="historical", choices=("historical", "modern"))
    ap.add_argument("--work", required=True, type=Path)
    ap.add_argument("--dump-exe", type=Path)
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args(argv)
    js = a.work / f"snow_verification_{a.compat}.json"
    results = json.loads(js.read_text()) if (a.only and js.exists()) else {}
    ok_all = True
    for case in build_snow_cases(a.upstream, a.work):
        if a.only and case.name not in a.only:
            continue
        out = a.work / f"{case.name}_{a.compat}.txt"
        t0 = time.time()
        run_reference(a.exe, case.prj, out)
        t_ref = time.time() - t0
        times, ref, _ = read_output(out)
        # Python: record solute layers at the end of every WQ module run
        layers = {}
        wq_cls = [c for c in (WQPbsm, WQPbsmSnobal) if case.wq_dump]
        originals = {}
        for c in wq_cls:
            originals[c] = c.run

            def hooked(self, ctx, _orig=c.run, _names=WQ_DUMP[c.name]):
                _orig(self, ctx)
                for S in range(NSUB):
                    for h in range(ctx.nhru):
                        layers[(ctx.getstep(), S, h)] = [float(ctx.state[v][S, h]) for v in _names]
            c.run = hooked
        t0 = time.time()
        try:
            if case.forced:
                df = run_forced(case.prj, forced_inputs(case.forced, ref), compat=a.compat)
            else:
                df = run_python(case.prj, compat=a.compat)
        finally:
            for c, f in originals.items():
                c.run = f
        t_py = time.time() - t0
        ctx, mods = engine.last_run
        if list(df["time"]) != times:
            raise AssertionError(f"{case.name}: time axis differs")
        # a forced input is the C++ value itself; it is not a Python result
        stats = compare(ref, df, [v for v in case.compare if v not in {f[0] for f in case.forced}])
        ok = passed(stats)
        nh = next(iter(ref.values())).shape[1]
        hb = None
        for m in mods:
            if "hru_area" in m.p and "basin_area" in m.p:
                hb = np.asarray(m.p["hru_area"], float) / float(m.p["basin_area"][0])
        bud = {}
        for kind in case.budgets:
            rc, rp = budgets(kind, ref, hb), budgets(kind, df, hb)
            for k in rc:
                bud[k] = budget_summary(rc[k], rp[k], ref)
        uninit = {m.name: m.uninitialised_transport_reads for m in mods
                  if hasattr(m, "uninitialised_transport_reads")}
        hle = {m.name: getattr(m, "hle1_errors", 0) for m in mods if m.name == "SnobalCRHM"}
        wq = None
        if case.wq_dump and a.dump_exe and a.compat == "historical":
            C, wname = wq_dump_compare(a.dump_exe, case.prj, a.work)
            n = ex = 0
            worst = 0.0
            for k, cv in C.items():
                for x, y in zip(cv, layers[k]):
                    n += 1
                    if x == y or (x != x and y != y):
                        ex += 1
                    else:
                        worst = max(worst, abs(x - y))
            wq = dict(values=n, identical=ex, max_abs=worst, module=wname)
            ok &= (n > 0 and n == ex) or worst <= TOL_ABS
        ok_all &= ok
        results[case.name] = dict(notes=case.notes, forced=[list(f) for f in case.forced], steps=len(times),
                                  nhru=nh, first=times[0], last=times[-1],
                                  values=int(sum(s["n"] for s in stats.values())),
                                  seconds_cxx=round(t_ref, 2), seconds_python=round(t_py, 2), passed=ok,
                                  budgets=bud, uninitialised_transport_reads=uninit, hle1_fallbacks=hle,
                                  solute_layers=wq, variables=stats)
        worst = max(stats.items(), key=lambda kv: kv[1]["max_rel"] if kv[1]["max_abs"] > TOL_ABS else 0)
        exact = np.mean([s["exact"] for s in stats.values()])
        print(f"{case.name} [{a.compat}]: {'PASS' if ok else 'FAIL'} ({len(times)} steps x {nh} HRUs, "
              f"{results[case.name]['values']} values, {100 * exact:.2f}% bit-identical, worst {worst[0]} "
              f"abs {worst[1]['max_abs']:.2e}; py {t_py:.0f}s)" + (f" solutes {wq}" if wq else ""), flush=True)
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
