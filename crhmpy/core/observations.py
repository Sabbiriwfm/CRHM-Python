"""Reader for CRHM ``.obs`` observation files.

Follows ``ClassData::DataReadFile`` (upstream ``core/ClassData.cpp``):

* line 1: free description;
* header lines ``name count (units)`` declaring ``count`` columns each;
* filter lines starting with ``$`` (``$ToVar func(args)``);
* a ``#`` line ending the header;
* rows ``Y M D h m v1 v2 ...`` (or a decimal TDateTime as the first field).

Supported filters are translated from ``core/filter``.  Any other filter
raises ``NotImplementedError`` instead of being ignored.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

from . import cxx
from .project import read_text
from .timebase import encode24, frequency_from_interval

_DECL = re.compile(r"^\s*([A-Za-z_]\w*)\s+(\d+)\s*(.*)$")
# '$ToVar func(args) [(units) comment]'
_FILTER = re.compile(r"^\$\s*([A-Za-z_]\w*)\s+([A-Za-z_]\w*)\s*\(([^)]*)\)\s*(\([^)]*\))?.*$")


def _const_filter(op):
    def apply(data: Dict[str, np.ndarray], to: str, args: List[str]):
        src, c = args[0].strip(), float(args[1])
        if src not in data:
            raise ValueError(f"Filter source {src} not declared")
        data[to] = op(data[src], c)
    return apply


def estar(t):
    """core/Classfilter.cpp estar(t): saturation vapour pressure (kPa)."""
    t = np.asarray(t, float)
    with np.errstate(over="ignore", invalid="ignore"):
        return np.where(t > 0.0, 0.611 * cxx.cexp(17.27 * t / (t + 237.3)),
                        0.611 * cxx.cexp(21.88 * t / (t + 265.5)))


def _ea(data, to, args):
    """core/filter/Classea.cpp: ea = estar(t) * rh / 100."""
    t, rh = args[0].strip(), args[1].strip()
    data[to] = estar(data[t]) * data[rh] / 100.0


# core/filter/Classmul.cpp etc.: Data[Vs-1] = Data[0] (op) Constants[0]
FILTERS = {
    "ea": _ea,
    "mul": _const_filter(lambda a, c: a * c),
    "add": _const_filter(lambda a, c: a + c),
    "sub": _const_filter(lambda a, c: a - c),
    "div": _const_filter(lambda a, c: a / c),
}


@dataclass
class ObsFile:
    path: Path
    description: str
    declared: Dict[str, Tuple[int, str]]          # name -> (count, units)
    filters: List[str]
    times: np.ndarray                             # TDateTime per row
    data: Dict[str, np.ndarray] = field(default_factory=dict)  # name -> (rows, count)

    @property
    def freq(self) -> int:
        return frequency_from_interval(self.times[0], self.times[1])

    @property
    def first_dt(self) -> float:
        return float(self.times[0])

    def column(self, name: str, station: int) -> np.ndarray:
        """1-based station index; CRHM clamps with min(HRU_OBS, cnt)."""
        a = self.data[name]
        return a[:, min(station, a.shape[1]) - 1]


def read_obs(path) -> ObsFile:
    text, _ = read_text(path)
    lines = text.splitlines()
    description = lines[0]
    declared: Dict[str, Tuple[int, str]] = {}
    filters: List[str] = []
    i = 1
    while i < len(lines) and not lines[i].startswith("#"):
        s = lines[i].strip()
        i += 1
        if not s:
            continue
        if s.startswith("$"):
            filters.append(s)
            continue
        m = _DECL.match(s)
        if not m:
            raise ValueError(f"{path}: unrecognised header line {s!r}")
        name, cnt, units = m.group(1), int(m.group(2)), m.group(3).strip()
        if name in declared:
            raise ValueError(f"{path}: duplicate observation {name}")
        declared[name] = (cnt, units)
    if i >= len(lines):
        raise ValueError(f"{path}: no '#' header terminator")
    ncols = sum(c for c, _ in declared.values())
    rows = [ln.split() for ln in lines[i + 1:] if ln.strip()]
    if not rows:
        raise ValueError(f"{path}: no data rows")
    decimal_time = "." in rows[0][0] and len(rows[0]) == 1 + ncols
    nt = 1 if decimal_time else 5
    if len(rows[0]) - nt < ncols:
        raise ValueError(f"{path}: header declares more observations than data columns")
    times = np.empty(len(rows))
    vals = np.empty((len(rows), ncols))
    for k, r in enumerate(rows):
        if len(r) < nt + ncols:
            raise ValueError(f"{path}: row {k + 1} too short")
        if decimal_time:
            times[k] = float(r[0])
        else:
            y, mo, d, h, mi = (int(x) for x in r[:5])
            times[k] = encode24(y, mo, d, h, mi)
        vals[k] = [float(x) for x in r[nt:nt + ncols]]
    data = {}
    c = 0
    for name, (cnt, _) in declared.items():
        data[name] = vals[:, c:c + cnt].copy()
        c += cnt
    for f in filters:
        m = _FILTER.match(f)
        if not m:
            raise NotImplementedError(f"{path}: unsupported filter syntax {f!r}")
        to, fn, args = m.group(1), m.group(2), [a for a in m.group(3).split(",")]
        if fn not in FILTERS:
            raise NotImplementedError(
                f"{path}: observation filter '{fn}' is not translated yet ({f!r}); "
                "use the native backend for this project")
        FILTERS[fn](data, to, args)
    return ObsFile(Path(path), description, declared, filters, times, data)
