"""Export compact test fixtures from a completed verification run.

For every case the project, a truncated observation file and the first
``days`` days of the full-precision C++ reference output are written to
``tests/data/<case>/`` so that ``pytest`` can verify the translations without
compiling CRHM.  Observation data derived from upstream ``badlake.obs`` are
redistributed under GPL-3.0 with attribution (see tests/data/README.md).
"""
from __future__ import annotations

import argparse
import json
import sys
from datetime import date, timedelta
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cases import build_cases, build_independent_cases  # noqa: E402
from crhmpy.core.project import Project  # noqa: E402
from reference import read_output  # noqa: E402


def export(case, work: Path, dest: Path, days: int, independent: bool) -> None:
    times, ref, _ = read_output(work / f"{case.name}_ref.txt")
    prj = Project.read(case.prj)
    obs_src = prj.observation_paths()[0]
    lines = obs_src.read_text(encoding="latin-1").splitlines()
    hdr = next(i for i, x in enumerate(lines) if x.startswith("#") and i > 0)
    data = [x for x in lines[hdr + 1:] if x.strip()]
    from crhmpy.core.observations import read_obs
    freq = read_obs(obs_src).freq
    k = days * freq
    d = dest / case.name
    d.mkdir(parents=True, exist_ok=True)
    obs_name = obs_src.name
    (d / obs_name).write_text("\n".join(lines[:hdr + 1] + data[:k + 2 * freq]) + "\n", encoding="latin-1")
    (y, m, dd, *_), _ = prj.dates
    end = date(y, m, dd) + timedelta(days=days)
    prj.set_section("Observations", [obs_name])
    prj.set_section("Dates", [f"{y} {m} {dd}", f"{end.year} {end.month} {end.day}"])
    prj.write(d / "project.prj")
    keep = set(case.compare) | set(case.forced)
    np.savez_compressed(d / "reference.npz", times=np.array(times[:k]),
                        **{v: ref[v][:k] for v in keep})
    (d / "case.json").write_text(json.dumps(dict(name=case.name, modules=case.modules, forced=case.forced,
                                                 compare=case.compare, notes=case.notes,
                                                 independent=independent, steps=k), indent=2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--upstream", required=True, type=Path)
    ap.add_argument("--work", required=True, type=Path)
    ap.add_argument("--dest", default=Path(__file__).resolve().parents[1] / "tests/data", type=Path)
    a = ap.parse_args()
    for c in build_cases(a.upstream, a.work):
        export(c, a.work, a.dest, 365 if c.name.startswith("D") else 45, False)
    for c in build_independent_cases(a.upstream, a.work):
        export(c, a.work, a.dest, 365 if "daily" in c.name else 45, True)


if __name__ == "__main__":
    main()
