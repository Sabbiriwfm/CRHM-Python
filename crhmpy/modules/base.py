"""Minimal module framework for the independent Python engine.

Each translated module declares its parameters with the upstream defaults and
ranges, its inputs (``getvar``) and outputs (``declvar``), and implements
``init`` and ``run`` with the same control flow as the C++ ``init``/``run``.

State is held in ``Context.state`` as NumPy arrays shaped ``(nhru,)`` or, for
``NFREQ`` variables, ``(Freq, nhru)``.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional

import warnings

import numpy as np

from ..core.timebase import Clock


class UnsupportedModuleError(NotImplementedError):
    pass


@dataclass
class ParamDecl:
    name: str
    default: float
    lo: float
    hi: float
    units: str = ""
    layers: int = 1
    series: bool = False      # upstream default ends with '!' ("[1, 2, 3!]"): 1, 2, ..., nhru
    dim: str = "nhru"         # "nhru" or "basin" (one value)
    integer: bool = False     # declared as long in C++
    default_values: tuple = ()  # upstream default such as "[0.1, 0.25, 1.0]": later HRUs repeat the last


@dataclass
class Context:
    clock: Clock
    nhru: int
    state: Dict[str, np.ndarray] = field(default_factory=dict)
    # observation access: name -> callable(DTindx) -> (nhru,) array, plus daily functions
    obs: Dict[str, Callable] = field(default_factory=dict)
    log: List[str] = field(default_factory=list)
    obsset: Optional[object] = None   # crhmpy.core.obsdata.ObservationSet

    @property
    def Freq(self) -> int:
        return self.clock.Freq

    def getstep(self) -> int:
        return self.clock.getstep()

    def warn(self, msg: str) -> None:
        self.log.append("WARNING " + msg)


class Module:
    name: str = ""
    upstream: str = ""          # upstream source file
    upstream_version: str = ""  # registration date in NewModules.cpp
    variations: tuple = (0,)
    params: tuple = ()
    outputs: tuple = ()
    inputs: tuple = ()
    # declobsfunc declarations: (variations, observation, function variable, kind)
    obs_functions: tuple = ()

    # algorithm versions this translation can reproduce ("historical" = crhmcode 72c845a9,
    # "modern" = crhmcode a41bf5af); modules whose code is identical in both list both
    compat_modes: tuple = ("historical", "modern")

    def __init__(self, variation: int = 0, param_values: Optional[Dict[str, np.ndarray]] = None,
                 compat: str = "historical"):
        if compat not in self.compat_modes:
            raise UnsupportedModuleError(f"{self.name}: compatibility mode {compat!r} not available "
                                         f"(available {self.compat_modes})")
        self.compat = compat
        if variation not in self.variations:
            raise UnsupportedModuleError(
                f"{self.name}#{variation}: variation not translated (available {self.variations})")
        self.variation = variation
        self.p: Dict[str, np.ndarray] = {}
        self._given = param_values or {}

    def bind_params(self, nhru: int) -> None:
        for d in self.params:
            n = 1 if d.dim == "basin" else nhru
            v = self._given.get(d.name)
            if v is None:
                if d.series:       # Myparser '!': continue the series by +1 per HRU
                    v = np.tile(np.arange(1, n + 1, dtype=float), (d.layers, 1))
                elif d.default_values:   # Myparser ']': remaining columns take the last value
                    dv = list(d.default_values)[:n]
                    dv += [dv[-1]] * (n - len(dv))
                    v = np.tile(np.array(dv, float), (d.layers, 1))
                else:
                    v = np.full((d.layers, n), float(d.default))
                # Myparser clips declared defaults to the declared range (e.g. SnobalCRHM
                # z_g "[0.01]" with range 0.1-1.0 becomes 0.1); project values are not clipped
                v = np.clip(np.asarray(v, float), d.lo, d.hi)
            v = np.asarray(v, float)
            if v.ndim == 1:
                v = v[None, :]
            if v.shape[1] != n:
                raise ValueError(f"{self.name}: parameter {d.name} has {v.shape[1]} values, expected {n}")
            if d.integer:
                v = np.trunc(v)
            if np.any(v < d.lo) or np.any(v > d.hi):
                # CRHMmain's project loader stores values read from a .prj as
                # written (no clipping); only declared defaults pass through
                # Myparser, which clips them.  Follow upstream and warn.
                warnings.warn(f"{self.name}: parameter {d.name} outside "
                              f"[{d.lo}, {d.hi}]; used as given (upstream "
                              "does not clip project values)", stacklevel=2)
            self.p[d.name] = v[0] if d.layers == 1 else v

    def init(self, ctx: Context) -> None:  # pragma: no cover - overridden
        pass

    def run(self, ctx: Context) -> None:  # pragma: no cover - overridden
        raise NotImplementedError
