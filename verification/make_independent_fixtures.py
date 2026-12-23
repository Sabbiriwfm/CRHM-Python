"""Export compact pytest fixtures for the obs (v1.22), canopy/albedo (v1.30, no forced SWE since v1.40),
modern-compat (v1.30) and snow (v1.40, historical and modern) cases.

For every case the project, observation files trimmed to a window around the
first ``days`` days of the run, and that part of the 17-digit C++ reference
output are written to ``tests/data/<case>/``.  When ``--exe`` is given the
trimmed fixture project is run on the C++ engine as well and must reproduce
the stored reference exactly, which proves that trimming did not change the
problem.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from datetime import date, timedelta
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from crhmpy.core.observations import read_obs  # noqa: E402
from crhmpy.core.project import Project  # noqa: E402
from crhmpy.core.timebase import encode_datetime  # noqa: E402
from canopy_cases import build_canopy_cases, forced_inputs  # noqa: E402
from obs_cases import build_obs_cases  # noqa: E402
from reference import read_output, run_reference  # noqa: E402

DAYS = {"O1": 45, "O2": 12, "O3": 30, "O4": 30, "O5": 30, "O6": 60, "O7": 365, "O8": 30,
        "C1": 120, "C2": 40, "C3": 40, "C4": 40, "C5": 40, "C6": 40, "C7": 75, "C8": 365, "C9": 45, "M1": 30}
REFERENCE = {"historical": "crhmcode 72c845a9, 17-digit output",
             "modern": "crhmcode a41bf5af, 17-digit output"}
SNOW_DAYS = {"S1": 75, "S2": 45, "S3": 45, "S4": 45, "S5": 45, "S6": 45, "S7": 90, "S8": 40, "S9": 40,
             "S10": 90, "S11": 40, "S12": 60, "S13": 45}
LEAD_DAYS = 20      # rows kept before the run start (exercise DTmin > 0 and IndxMin offsets)


def _trim(src: Path, dst: Path, t0: float, t1: float) -> None:
    """Keep rows in the days (t0, t1]; a daily file keeps its 00:00 row of day t0."""
    lines = src.read_text(encoding="latin-1").splitlines()
    hdr = next(i for i, x in enumerate(lines) if x.startswith("#") and i > 0)
    o = read_obs(src)
    times = o.times
    lo = t0 - 1e-6 if o.freq == 1 else t0 + 1e-6
    data = [x for x in lines[hdr + 1:] if x.strip()]
    keep = [x for x, t in zip(data, times) if lo <= t <= t1 + 1e-6]
    dst.write_text("\n".join(lines[:hdr + 1] + keep) + "\n", encoding="latin-1")


def export(case, work: Path, dest: Path, days: int, exe: Path | None, compat: str = "historical",
           tag: str | None = None) -> None:
    tag = tag or ("_ref" if compat == "historical" else f"_{compat}")
    times, ref, _ = read_output(work / f"{case.name}{tag}.txt")
    prj = Project.read(case.prj)
    (y, m, dd, *_), _ = prj.dates
    start = date(y, m, dd)
    end = start + timedelta(days=days)
    t_start = encode_datetime(start.year, start.month, start.day)
    t_end = encode_datetime(end.year, end.month, end.day)
    d = dest / (case.name if compat == "historical" else f"{case.name}_{compat}")
    d.mkdir(parents=True, exist_ok=True)
    n = min(days * read_obs(prj.observation_paths()[0]).freq, len(times))
    names = []
    for k, src in enumerate(prj.observation_paths()):
        lo = math.floor(read_obs(src).times[0]) if k == 0 else -1e9
        lo = max(lo, t_start - LEAD_DAYS)
        _trim(src, d / src.name, lo, t_end + 2)
        names.append(src.name)
    prj.set_section("Observations", names)
    prj.set_section("Dates", [f"{y} {m} {dd}", f"{end.year} {end.month} {end.day}"])
    prj.write(d / "project.prj")
    forced = list(getattr(case, "forced", []) or [])
    fnames = {f[0] for f in forced}
    compare_vars = [v for v in case.compare if v not in fnames]     # a forced input is not a result
    arrays = {v: ref[v] for v in compare_vars}
    for var, vals, _, _ in forced_inputs(forced, ref):
        arrays[var] = vals                       # derived inputs are stored as forced values
    np.savez_compressed(d / "reference.npz", times=np.array(times[:n]),
                        **{v: a[:n] for v, a in arrays.items()})
    (d / "case.json").write_text(json.dumps(dict(name=case.name, modules=[], forced=[],
                                                 forced_inputs=[list(f[:3]) for f in forced],
                                                 compare=compare_vars, notes=case.notes,
                                                 independent=not forced, steps=n,
                                                 compat=compat,
                                                 reference=REFERENCE[compat]), indent=2))
    if exe:
        out = work / f"{case.name}_fixture{tag}.txt"
        run_reference(exe, d / "project.prj", out)
        t2, r2, _ = read_output(out)
        assert t2[:n] == times[:n], case.name
        for v in compare_vars:
            assert np.array_equal(r2[v][:n], ref[v][:n]), f"{case.name}: trimmed fixture changes {v}"
        for log in d.glob("crhmRun*.log"):
            log.unlink()
    print(case.name, n, "steps")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--upstream", required=True, type=Path)
    ap.add_argument("--work", required=True, type=Path)
    ap.add_argument("--exe", type=Path, help="engine that made the reference (historical or modern)")
    ap.add_argument("--compat", choices=("historical", "modern"), default="historical",
                    help="modern: export --only cases from verify_compat.py output (*_modern.txt)")
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--set", choices=("obs", "canopy", "compat", "snow", "all"), default="all")
    ap.add_argument("--canopy-work", type=Path)
    ap.add_argument("--dest", default=Path(__file__).resolve().parents[1] / "tests/data", type=Path)
    a = ap.parse_args()
    if a.set == "snow":
        from snow_cases import build_snow_cases
        for c in build_snow_cases(a.upstream, a.work):
            if not a.only or c.name in a.only:
                export(c, a.work, a.dest, SNOW_DAYS[c.name.split("_")[0]], a.exe, a.compat, tag=f"_{a.compat}")
        return
    if a.set == "compat":
        from verify_compat import build_compat_cases
        for c in build_compat_cases(a.upstream, a.work):
            if not a.only or c.name in a.only:
                export(c, a.work, a.dest, DAYS[c.name[:2]], a.exe, "modern")
        return
    ap_cases = build_obs_cases(a.upstream, a.work) if a.set in ("obs", "all") else []
    if a.set in ("canopy", "all"):
        ap_cases += build_canopy_cases(a.upstream, a.canopy_work or a.work)
    for c in ap_cases:
        if a.only and c.name not in a.only:
            continue
        w = (a.canopy_work or a.work) if c.name.startswith("C") else a.work
        export(c, w, a.dest, DAYS[c.name[:2]], a.exe)


if __name__ == "__main__":
    main()
