"""Observation framework: several observation files on one model clock.

Translated from upstream crhmcode (historical reference commit 72c845a9):

* ``ClassData::DataReadFile``   - per-file ``Freq``, ``IndxMin``, ``Lines``, ``IndxMax``;
* ``CRHMmain::OpenObsFile``     - global ``Freq``/``Interval`` from the first file, ``ModN``;
* ``CRHMmain::DoObsStatus``     - ``GoodDay``/``GoodInterval`` per file and time step;
* ``ClassVar::ReadVar``         - interval value through the ``HRU_OBS`` indirection;
* ``ClassVar::Intvl/Avg/Min/Max/Dtot/Tot/First/Last/Pos/Count/Count0``
                                - daily observation functions (``declobsfunc``);
* ``ClassVar::review_HRU_OBS``  - default ``HRU_OBS`` table row of each observation.

Where upstream reads outside its data buffer (an observation file that does
not cover the run period) the behaviour is undefined in C++; this module raises
``ObservationCoverageError`` instead of returning arbitrary numbers.
Sparse observation files (irregular time stamps) are rejected explicitly.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

import numpy as np

from .observations import ObsFile

# ClassVar::review_HRU_OBS - default row of the HRU_OBS table (0-based)
_DEFAULT_ROW = {"t": 0, "t_max": 0, "t_min": 0, "rh": 0, "ea": 0, "p": 1, "ppt": 1, "u": 2,
                "Qsi": 3, "SunAct": 3, "Qli": 3}

# HRU_index given to declreadobs by translated modules (CRHM::HRUOBSTYPES - 1).
# A declreadobs call overrides review_HRU_OBS for that observation.
DECLARED_ROW = {"u": 2, "ppt": 1, "p": 1, "t_max": 0, "t_min": 0, "obs_snow": 3, "obs_rain": 3,
                "SunAct": 3, "Qsi": 3, "QsiD_Obs": 3, "QsiDObs": 3, "Qli": 3}


def hru_obs_row(name: str) -> int:
    if name in DECLARED_ROW:
        return DECLARED_ROW[name]
    return _DEFAULT_ROW.get(name, 4)


class ObservationCoverageError(ValueError):
    """An observation is requested outside the period its file covers."""


def _veto_freq(freq: int) -> int:
    """ClassData::Veto_Freq."""
    ok = (1, 2, 3, 4, 6, 8, 12, 24, 48, 72, 96, 144, 192, 288)
    if freq <= 1:
        return 1
    if freq >= ok[13]:
        return ok[13]
    for ii in range(1, 14):
        if freq <= ok[ii]:
            return ok[ii - 1] if (freq - ok[ii - 1]) < (ok[ii] - freq) else ok[ii]
    return -1


@dataclass
class Source:
    """One observation file positioned on the model clock (ClassData)."""
    obs: ObsFile
    first: bool
    Freq: int
    Interval: float
    IndxMin: int
    IndxMax: int
    Lines: int
    ModN: int = 1
    GoodDay: bool = True
    GoodInterval: bool = True


class ObservationSet:
    """All observation files of a project, in project order."""

    def __init__(self, files: Sequence[ObsFile]):
        if not files:
            raise ValueError("No observation files")
        self.sources: List[Source] = []
        self.var_source: Dict[str, Source] = {}
        DTstart = DTend = None
        for k, f in enumerate(files):
            if len(f.times) < 2:
                raise NotImplementedError(f"{f.path}: one-line observation files are not supported yet")
            Dt1, Dt2_second = float(f.times[0]), float(f.times[1])
            Interval = Dt2_second - Dt1
            if Interval > 1.0:
                raise NotImplementedError(f"{f.path}: sparse observation files are not supported yet")
            Freq = _veto_freq(int(1.0 / Interval + 0.8 * Interval))
            Interval = 1.0 / Freq
            step = np.diff(f.times)
            if np.any(np.abs(step - Interval) > 1e-5):
                raise NotImplementedError(f"{f.path}: irregular (sparse) time stamps are not supported yet")
            if k == 0:
                IndxMin = 0
                DTstart = math.floor(Dt1)
            else:
                IndxMin = int(math.floor((Dt1 - DTstart) * Freq + Interval / 2.0))
                if Interval != 1:
                    IndxMin -= 1
            mid = math.floor(Dt1) + Interval
            if Dt1 > mid + 0.00002 or (Dt1 < mid - 0.00002 and Interval < 1.0):
                # upstream logs "First interval must start at midnight + interval!"
                if IndxMin == 0:
                    IndxMin = int((Dt1 - math.floor(Dt1)) / Interval - 1)
                if k == 0:
                    raise NotImplementedError(
                        f"{f.path}: first observation is not at midnight + interval; "
                        "upstream re-indexes such files and this is not translated")
            Dt2 = float(f.times[-1])
            if DTend is None:
                DTend = Dt2
            if DTend < Dt2:
                Dt2 = DTend
            Lines = int(math.ceil((Dt2 - Dt1 + 1.0 / (Freq * 2)) * Freq))
            Lines = min(Lines, len(f.times))
            if k > 0 and f.filters and IndxMin != 0:
                raise NotImplementedError(
                    f"{f.path}: filters in a secondary observation file that starts after the "
                    "first are applied to the wrong rows upstream (Classfilter uses IndxMin..IndxMax "
                    "as buffer rows); not reproduced")
            src = Source(f, k == 0, Freq, Interval, IndxMin, IndxMin + Lines - 1, Lines)
            self.sources.append(src)
            for name in f.data:
                if name in self.var_source:
                    raise NotImplementedError(
                        f"observation '{name}' appears in more than one file "
                        f"({self.var_source[name].obs.path.name}, {f.path.name})")
                self.var_source[name] = src
        self.Freq = self.sources[0].Freq
        self.Interval = self.sources[0].Interval
        self.DTstart = DTstart
        self.first_dt = float(files[0].times[0])
        self.first_Dt2 = float(files[0].times[-1])
        for s in self.sources:
            s.ModN = self.Freq // s.Freq
            if s.ModN == 0:
                raise ValueError("Observation files are in a incompatible order. "
                                 "Make sure the first observation file has the shorter interval.")

    # ------------------------------------------------------------------
    def __contains__(self, name: str) -> bool:
        return name in self.var_source

    def count(self, name: str) -> int:
        return self.var_source[name].obs.data[name].shape[1]

    def update_status(self, DTindx: int) -> None:
        """CRHMmain::DoObsStatus for regular (non-sparse) files."""
        for k, s in enumerate(self.sources):
            s.GoodInterval = True
            if k == 0:
                s.GoodDay = True
                continue
            Index = DTindx // s.ModN
            if Index < s.IndxMin or Index > s.IndxMax:
                s.GoodInterval = False
                s.GoodDay = False
                continue
            if Index % s.Freq == 0:
                s.GoodDay = True
                if s.Freq <= 1:
                    continue
                Index += s.Freq // s.ModN - 1
                if Index < s.IndxMin or Index > s.IndxMax:
                    s.GoodDay = False
                continue
            if s.GoodDay:
                s.GoodInterval = True
            elif Index < s.IndxMin or Index > s.IndxMax:
                s.GoodInterval = False

    def _column_index(self, name: str, hru_obs: np.ndarray) -> np.ndarray:
        cnt = self.count(name)
        return np.minimum(hru_obs, cnt) - 1

    def _row(self, s: Source, Index: int, name: str) -> int:
        r = Index - s.IndxMin
        if r < 0 or r >= s.Lines:
            raise ObservationCoverageError(
                f"observation '{name}' ({s.obs.path.name}) has no data for model interval "
                f"{Index} (file rows cover {s.IndxMin}..{s.IndxMax}); upstream would read "
                "outside its buffer")
        return r

    def read(self, name: str, DTindx: int, hru_obs: np.ndarray) -> np.ndarray:
        """ClassVar::ReadVar for an NHRU observation (regular file)."""
        s = self.var_source[name]
        a = s.obs.data[name]
        r = self._row(s, DTindx // s.ModN, name)
        return a[r, self._column_index(name, hru_obs)].astype(float)

    def function(self, kind: str, name: str, DTindx: int, hru_obs: np.ndarray, Freq: int):
        """Daily observation function evaluated at the start of a day."""
        s = self.var_source[name]
        a = s.obs.data[name]
        col = self._column_index(name, hru_obs)
        if kind == "INTVL":           # ClassVar::Intvl - Global::Freq rows, (DTindx+tt)/ModN
            out = np.empty((Freq, len(hru_obs)))
            fc = np.maximum(col, 0)
            for tt in range(Freq):
                out[tt] = a[self._row(s, (DTindx + tt) // s.ModN, name), fc]
            return out
        Index = DTindx // s.ModN
        if kind == "FIRST":
            return a[self._row(s, Index, name), col].astype(float)
        if kind == "LAST":
            return a[self._row(s, Index + s.Freq - 1, name), col].astype(float)
        rows = []
        while True:                   # do { ... } while (++Index % File.Freq != 0)
            rows.append(a[self._row(s, Index, name), np.maximum(col, 0)])
            Index += 1
            if Index % s.Freq == 0:
                break
        if kind == "AVG":
            acc = np.zeros(len(hru_obs))
            for r in rows:
                acc = acc + r
            return acc / len(rows)
        if kind == "DTOT":
            acc = np.zeros(len(hru_obs))
            for r in rows:
                acc = acc + r
            return acc
        if kind == "MAX":
            acc = np.full(len(hru_obs), -100000.0)
            for r in rows:
                acc = np.where(r > acc, r, acc)
            return acc
        if kind == "MIN":
            acc = np.full(len(hru_obs), 100000.0)
            for r in rows:
                acc = np.where(r < acc, r, acc)
            return acc
        # POS (upstream column index differs: min(HRU_OBS, cnt-1)), TOT (running
        # total), PEAK, COUNT and COUNT0 are not used by translated modules yet.
        raise NotImplementedError(f"observation function {kind} not translated")


@dataclass
class ObsFunction:
    """A ``declobsfunc`` variable: evaluated at the start of each day."""
    module: str
    source: str
    kind: str
    values: Optional[np.ndarray] = None
    custom: Optional[object] = None      # callable(ObsFunction, ctx) - do_t_day, do_ppt, ...
    meta: dict = field(default_factory=dict)
