"""Run all radiation verification cases and write a report.

Usage:
    python verification/verify_radiation.py --upstream <crhmcode checkout> \
        --exe <full-precision crhm> --work <dir> [--save-reference <dir>]
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cases import build_cases, build_independent_cases  # noqa: E402
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from crhmpy.engine import run_python  # noqa: E402
from forced import run_forced  # noqa: E402
from reference import read_output, run_reference  # noqa: E402

TOL_REL = 1e-12


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--upstream", required=True, type=Path)
    ap.add_argument("--exe", required=True, type=Path)
    ap.add_argument("--work", required=True, type=Path)
    ap.add_argument("--save-reference", type=Path)
    a = ap.parse_args(argv)
    results = {}
    ok_all = True
    for case in build_cases(a.upstream, a.work):
        out = a.work / (case.name + "_ref.txt")
        t0 = time.time()
        run_reference(a.exe, case.prj, out)
        t_ref = time.time() - t0
        times, ref, units = read_output(out)
        t0 = time.time()
        stats, _ = run_forced(case.prj, ref, case.modules, case.forced, case.compare)
        t_py = time.time() - t0
        passed = all(s["max_rel"] <= TOL_REL or s["max_abs"] <= 1e-12 for s in stats.values())
        ok_all &= passed
        results[case.name] = dict(notes=case.notes, modules=case.modules, forced=case.forced,
                                  steps=len(times), nhru=next(iter(ref.values())).shape[1],
                                  first=times[0], last=times[-1], seconds_cxx=round(t_ref, 2),
                                  seconds_python=round(t_py, 2), passed=passed, variables=stats)
        print(f"{case.name}: {'PASS' if passed else 'FAIL'} ({len(times)} steps)")
        for k, s in stats.items():
            print(f"   {k:12s} max_abs={s['max_abs']:.2e} max_rel={s['max_rel']:.2e} identical={100 * s['exact']:.1f}%")
        if a.save_reference:
            a.save_reference.mkdir(parents=True, exist_ok=True)
            np.savez_compressed(a.save_reference / f"{case.name}.npz", times=np.array(times),
                                **{k: v for k, v in ref.items()})
    for case in build_independent_cases(a.upstream, a.work):
        out = a.work / (case.name + "_ref.txt")
        run_reference(a.exe, case.prj, out)
        times, ref, units = read_output(out)
        t0 = time.time()
        df = run_python(case.prj)
        t_py = time.time() - t0
        if list(df["time"]) != times:
            raise AssertionError(f"{case.name}: time axis differs")
        stats = {}
        for k in case.compare:
            nh = ref[k].shape[1]
            b = df[[f"{k}({h + 1})" for h in range(nh)]].to_numpy()
            d = np.abs(ref[k] - b)
            stats[k] = dict(max_abs=float(d.max()),
                            max_rel=float((d / np.maximum(np.abs(ref[k]), 1e-300))[np.abs(ref[k]) > 1e-12].max(initial=0.0)),
                            n=int(b.size), exact=float(np.mean(ref[k] == b)))
        passed = all(s["max_rel"] <= TOL_REL or s["max_abs"] <= 1e-12 for s in stats.values())
        ok_all &= passed
        results[case.name] = dict(notes=case.notes, independent=True, steps=len(times),
                                  nhru=next(iter(ref.values())).shape[1], first=times[0], last=times[-1],
                                  seconds_python=round(t_py, 2), passed=passed, variables=stats)
        print(f"{case.name}: {'PASS' if passed else 'FAIL'} ({len(times)} steps, independent)")
        for k, s in stats.items():
            print(f"   {k:12s} max_abs={s['max_abs']:.2e} max_rel={s['max_rel']:.2e} identical={100 * s['exact']:.1f}%")
    (a.work / "radiation_verification.json").write_text(json.dumps(results, indent=2))
    print("ALL PASS" if ok_all else "FAILURES PRESENT")
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
