"""Run the independent obs verification cases against the C++ reference.

Usage:
    python verification/verify_obs.py --upstream <crhmcode checkout> \\
        --exe <historical 17-digit crhm> --work <dir> [--only NAME ...]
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
from crhmpy.engine import run_python  # noqa: E402
from obs_cases import build_obs_cases  # noqa: E402
from reference import read_output, run_reference  # noqa: E402

TOL_REL = 1e-12
TOL_ABS = 1e-12


def compare(ref, df, names):
    stats = {}
    for k in names:
        nh = ref[k].shape[1]
        b = df[[f"{k}({h + 1})" for h in range(nh)]].to_numpy()
        a = ref[k]
        d = np.abs(a - b)
        big = np.abs(a) > 1e-12
        stats[k] = dict(max_abs=float(d.max()),
                        max_rel=float((d[big] / np.abs(a[big])).max(initial=0.0)),
                        n=int(b.size), exact=float(np.mean(a == b)))
    return stats


def passed(stats):
    return all(s["max_rel"] <= TOL_REL or s["max_abs"] <= TOL_ABS for s in stats.values())


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--upstream", required=True, type=Path)
    ap.add_argument("--exe", required=True, type=Path)
    ap.add_argument("--work", required=True, type=Path)
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args(argv)
    results, ok_all = {}, True
    for case in build_obs_cases(a.upstream, a.work):
        if a.only and case.name not in a.only:
            continue
        out = a.work / (case.name + "_ref.txt")
        t0 = time.time()
        run_reference(a.exe, case.prj, out)
        t_ref = time.time() - t0
        times, ref, _ = read_output(out)
        t0 = time.time()
        df = run_python(case.prj)
        t_py = time.time() - t0
        if list(df["time"]) != times:
            raise AssertionError(f"{case.name}: time axis differs")
        stats = compare(ref, df, case.compare)
        ok = passed(stats)
        ok_all &= ok
        nh = next(iter(ref.values())).shape[1]
        results[case.name] = dict(notes=case.notes, independent=True, steps=len(times), nhru=nh,
                                  first=times[0], last=times[-1], values=int(sum(s["n"] for s in stats.values())),
                                  seconds_cxx=round(t_ref, 2), seconds_python=round(t_py, 2),
                                  passed=ok, variables=stats)
        worst = max(stats.items(), key=lambda kv: kv[1]["max_rel"])
        print(f"{case.name}: {'PASS' if ok else 'FAIL'} ({len(times)} steps x {nh} HRUs, "
              f"worst {worst[0]} rel {worst[1]['max_rel']:.2e}, py {t_py:.0f}s)")
        if not ok:
            for k, s in stats.items():
                if not (s["max_rel"] <= TOL_REL or s["max_abs"] <= TOL_ABS):
                    print(f"   {k:18s} max_abs={s['max_abs']:.3e} max_rel={s['max_rel']:.3e} "
                          f"identical={100 * s['exact']:.2f}%")
    (a.work / "obs_verification.json").write_text(json.dumps(results, indent=2))
    print("ALL PASS" if ok_all else "FAILURES PRESENT")
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
