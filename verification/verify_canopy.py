"""Run the canopy/albedo verification cases (no forced SWE since v1.40) against the C++ reference.

Usage:
    python verification/verify_canopy.py --upstream <crhmcode checkout> \\
        --exe <historical 17-digit crhm> --work <dir> [--only NAME ...]
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from canopy_cases import build_canopy_cases, forced_inputs  # noqa: E402
from crhmpy.engine import run_forced  # noqa: E402
from reference import read_output, run_reference  # noqa: E402
from verify_obs import TOL_ABS, TOL_REL, compare, passed  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--upstream", required=True, type=Path)
    ap.add_argument("--exe", required=True, type=Path)
    ap.add_argument("--work", required=True, type=Path)
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args(argv)
    results, ok_all = {}, True
    for case in build_canopy_cases(a.upstream, a.work):
        if a.only and case.name not in a.only:
            continue
        out = a.work / (case.name + "_ref.txt")
        t0 = time.time()
        run_reference(a.exe, case.prj, out)
        t_ref = time.time() - t0
        times, ref, _ = read_output(out)
        forced = forced_inputs(case.forced, ref)
        t0 = time.time()
        df = run_forced(case.prj, forced)
        t_py = time.time() - t0
        if list(df["time"]) != times:
            raise AssertionError(f"{case.name}: time axis differs")
        stats = compare(ref, df, case.compare)
        ok = passed(stats)
        ok_all &= ok
        nh = next(iter(ref.values())).shape[1]
        results[case.name] = dict(notes=case.notes, forced=[list(f) for f in case.forced], steps=len(times),
                                  nhru=nh, first=times[0], last=times[-1],
                                  values=int(sum(s["n"] for s in stats.values())),
                                  seconds_cxx=round(t_ref, 2), seconds_python=round(t_py, 2),
                                  passed=ok, variables=stats)
        worst = max(stats.items(), key=lambda kv: kv[1]["max_rel"])
        exact = sum(s["exact"] * s["n"] for s in stats.values()) / max(1, sum(s["n"] for s in stats.values()))
        results[case.name]["bit_identical_fraction"] = exact
        print(f"{case.name}: {'PASS' if ok else 'FAIL'} ({len(times)} steps x {nh} HRUs, "
              f"forced {[f[0] for f in case.forced]}, {100 * exact:.2f}% bit-identical, "
              f"worst {worst[0]} rel {worst[1]['max_rel']:.2e}, py {t_py:.0f}s)", flush=True)
        if not ok:
            for k, s in stats.items():
                if not (s["max_rel"] <= TOL_REL or s["max_abs"] <= TOL_ABS):
                    print(f"   {k:18s} max_abs={s['max_abs']:.3e} max_rel={s['max_rel']:.3e} "
                          f"identical={100 * s['exact']:.2f}%")
    js = a.work / "canopy_verification.json"
    if a.only and js.exists():          # partial re-run: merge into earlier results
        merged = json.loads(js.read_text())
        merged.update(results)
        results = merged
    js.write_text(json.dumps(results, indent=2))
    print("ALL PASS" if ok_all else "FAILURES PRESENT")
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
