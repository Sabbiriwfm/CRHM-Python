"""Forced-input verification of translated modules against the C++ reference.

The translated Python modules run step by step on the same project and
observation file as the reference engine.  Variables produced by other
modules (``Albedo`` from ``albedo``, which is not yet translated, and - in these
radiation cases - ``hru_t``/``hru_ea``/``hru_rh`` from ``obs``, which is verified
separately in verify_obs.py) are injected from the reference output at every
step, so each module is checked on its own.  Translated
modules feed each other (``global`` -> ``calcsun`` -> ``longVt``/``netall``),
so errors would propagate and be detected.
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import Dict, List, Sequence

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from crhmpy.core.observations import read_obs  # noqa: E402
from crhmpy.core.project import Project  # noqa: E402
from crhmpy.core.timebase import Clock, encode_datetime  # noqa: E402
from crhmpy.modules.base import Context  # noqa: E402
from crhmpy.modules.radiation import Calcsun, Global, LongVt, Netall  # noqa: E402

REGISTRY = {"global": Global, "calcsun": Calcsun, "longVt": LongVt, "netall": Netall}
# ClassCRHM.cpp: HRU_OBS_indexed
OBS_TABLE = {"t": 0, "t_max": 0, "t_min": 0, "rh": 0, "ea": 0, "p": 1, "ppt": 1, "u": 2,
             "Qsi": 3, "SunAct": 3, "Qli": 3}


def module_params(prj: Project, module: str, cls) -> Dict[str, np.ndarray]:
    out = {}
    for d in cls.params:
        par = prj.param(module, d.name)
        if par is not None:
            out[d.name] = par.as_array(prj.nhru, d.layers)
    return out


def build(prj_path: Path, modules: Sequence[str]):
    prj = Project.read(prj_path)
    obs = read_obs(prj.observation_paths()[0])
    (y0, m0, d0, *_), (y1, m1, d1, *_) = prj.dates
    clock = Clock.for_run(obs.first_dt, obs.freq, encode_datetime(y0, m0, d0), encode_datetime(y1, m1, d1))
    nhru = prj.nhru
    hru_obs_par = prj.param("obs", "HRU_OBS")
    hru_obs = (hru_obs_par.as_array(nhru, 5).astype(int) if hru_obs_par is not None
               else np.tile(np.arange(1, nhru + 1), (5, 1)))
    ctx = Context(clock=clock, nhru=nhru)

    def station_cols(name):
        a = obs.data[name]
        st = np.minimum(hru_obs[OBS_TABLE.get(name, 4)], a.shape[1]) - 1
        return a[:, st]                       # (rows, nhru)

    def interval(name):
        cols = station_cols(name)
        return lambda c: cols[c.clock.DTindx]

    def day_rows(name, c):
        i0 = c.clock.DTindx
        return station_cols(name)[i0:i0 + c.Freq]

    def dtot(name):
        def f(c):
            acc = np.zeros(c.nhru)
            for row in day_rows(name, c):     # ClassVar::Dtot sequential sum
                acc = acc + row
            return acc
        return f

    def avg(name):
        def f(c):
            acc = np.zeros(c.nhru)
            rows = day_rows(name, c)
            for row in rows:                  # ClassVar::Avg: sum then / Count
                acc = acc + row
            return acc / len(rows)
        return f

    for nm in obs.data:
        ctx.obs[nm] = interval(nm)
    if "Qsi" in obs.data:
        ctx.obs["Qsitot"] = dtot("Qsi")
        ctx.obs["QsiDavg"] = avg("Qsi")
    mods = []
    for spec in modules:
        name, _, var = spec.partition("#")
        cls = REGISTRY[name]
        m = cls(int(var or 0), module_params(prj, name, cls))
        m.bind_params(nhru)
        mods.append(m)
    return prj, obs, ctx, mods


def run_forced(prj_path: Path, ref: Dict[str, np.ndarray], modules: Sequence[str],
               forced: Sequence[str], compare: Sequence[str]) -> Dict[str, Dict[str, float]]:
    prj, obs, ctx, mods = build(prj_path, modules)
    for m in mods:
        for k in forced:
            ctx.state.setdefault(k, np.zeros(ctx.nhru))
        m.init(ctx)
    T = ref[compare[0]].shape[0]
    res = {k: np.empty((T, ctx.nhru)) for k in compare}
    Freq = ctx.Freq
    for i, _ in enumerate(ctx.clock.steps()):
        if i >= T:
            break
        for k in forced:
            ctx.state[k] = ref[k][i]
        if "hru_t" in forced and ctx.clock.DTindx % Freq == 0:
            ctx.state["tday_intvls"] = ref["hru_t"][i:i + Freq]
            ctx.state["eaday_intvls"] = ref["hru_ea"][i:i + Freq]
        for m in mods:
            m.run(ctx)
        for k in compare:
            res[k][i] = ctx.state[k]
    stats = {}
    for k in compare:
        a, b = ref[k], res[k]
        d = np.abs(a - b)
        scale = np.maximum(np.abs(a), 1e-300)
        stats[k] = dict(max_abs=float(d.max()), max_rel=float((d / scale)[np.abs(a) > 1e-12].max(initial=0.0)),
                        n=int(a.size), exact=float(np.mean(a == b)))
    return stats, res
