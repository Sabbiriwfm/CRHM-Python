"""Generate and run full-precision C++ reference projects.

The reference engine is upstream crhmcode built with one change only:
``core/ReportStream.cpp`` prints 17 significant digits (``prec = 17``) instead
of 7, so that Python translations can be compared to ~1e-15 relative
precision.  No algorithmic code is modified.  See ``build_reference.sh``.
"""
from __future__ import annotations

import os
import subprocess
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple

import numpy as np

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from crhmpy.core.project import Project  # noqa: E402


def derive_project(src: Path, dst: Path, obs_files: Sequence[Path], modules: Sequence[str],
                   display: Iterable[Tuple[str, str]], extra_params: Sequence[str] = (),
                   dates: Tuple[str, str] | None = None) -> Project:
    """Copy a project, replace its observation paths, module list and output list."""
    p = Project.read(src)
    nhru = p.nhru
    p.set_section("Observations", [str(Path(o).resolve()) for o in obs_files])
    p.set_section("Modules", list(modules))
    if "Macros" in p.sections:
        p.set_section("Macros", [])          # derived projects never use macro modules
    if dates:
        p.set_section("Dates", list(dates))
    if extra_params:
        p.set_section("Parameters", p.sections["Parameters"] + list(extra_params))
    idx = " ".join(str(i) for i in range(1, nhru + 1))
    # an item (module, variable, n) displays only the first n elements (basin variables: n = 1)
    p.set_section("Display_Variable", [f"{d[0]} {d[1]} " + (idx if len(d) == 2 else
                                       " ".join(str(i) for i in range(1, d[2] + 1))) for d in display])
    for s in ("Display_Observation", "TChart", "Initial_State", "Final_State", "Summary_period"):
        if s in p.sections:
            p.order.remove(s)
            del p.sections[s]
    p.write(dst)
    return p


def run_reference(exe: Path, prj: Path, out: Path, timeout: int = 3600) -> Path:
    env = dict(os.environ, TZ="UTC")
    r = subprocess.run([str(exe), str(prj), "-o", str(out)], cwd=Path(prj).parent, env=env,
                       capture_output=True, text=True, timeout=timeout)
    if r.returncode or not out.exists() or out.stat().st_size == 0:
        raise RuntimeError(f"Reference run failed ({r.returncode}):\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}")
    return out


def read_output(path: Path) -> Tuple[List[str], Dict[str, np.ndarray], Dict[str, str]]:
    """Return ISO times, variables as (T, nhru) arrays, and units."""
    with open(path, encoding="latin-1") as f:
        names = f.readline().rstrip("\n").split("\t")
        units = f.readline().rstrip("\n").split("\t")
        rows = [ln.rstrip("\n").split("\t") for ln in f if ln.strip()]
    times = [r[0] for r in rows]
    vals = np.array([[float(x) for x in r[1:]] for r in rows])
    cols: Dict[str, List[Tuple[int, int]]] = {}
    for j, nm in enumerate(names[1:]):
        base, idx = nm[:-1].split("(")
        cols.setdefault(base, []).append((int(idx), j))
    out = {}
    unit_map = {}
    for base, lst in cols.items():
        lst.sort()
        out[base] = vals[:, [j for _, j in lst]]
        unit_map[base] = units[1 + lst[0][1]]
    return times, out, unit_map
