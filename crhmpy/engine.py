"""Independent Python engine (no C++).

The engine runs a project only when *every* module in it has a verified
translation; anything else is rejected with an explicit list of reasons
instead of being approximated.  Use ``crhmpy.native`` for such projects.

Translated (v1.40): ``basin``, ``global``, ``obs`` (0-2), ``calcsun`` (0-3),
``longVt`` (0-3), ``netall``, ``intcp``, ``albedo``, ``CanopyClearing`` (0-4),
``Annandale`` (0, 1), ``walmsley_wind``, ``NO_pbsm``, ``pbsm`` (0-3),
``ebsm`` (0-3), ``pbsmSnobal`` (0-3), ``SnobalCRHM`` (0-3), ``WQ_pbsm`` and
``WQ_pbsmSnobal`` (0-3).  ``CanopyClearing`` still needs ``hru_evap`` from an
evaporation module that is not translated, so projects using it need the
native engine; ``run_forced`` (for verification only) supplies that input
from a C++ run.

The run loop follows ``CRHMmain::RunClick`` for a simple (non-group) project:
for every interval ``DoObsStatus``; then, for every module in project order,
its daily observation functions (at ``DTindx % Freq == 0``) followed by its
``run``.  Interval observations are read on demand from the same
``ObservationSet``, which gives the values ``ClassVar::ReadVar`` would have
placed in the module's arrays.
"""
from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from .core.obsdata import ObservationSet, hru_obs_row
from .core.observations import read_obs
from .core.project import Project
from .core.timebase import Clock, encode_datetime, iso
from .modules.base import Context, UnsupportedModuleError
from .modules.albedo import Albedo
from .modules.annandale import Annandale, WalmsleyWind
from .modules.canopy import CanopyClearing, Intcp
from .modules.obs import Obs
from .modules.radiation import Basin, Calcsun, Global, LongVt, Netall
from .modules.snow import Ebsm, NoPbsm, Pbsm
from .modules.snobal import PbsmSnobal, SnobalCRHM
from .modules.wq_snow import WQPbsm, WQPbsmSnobal

TRANSLATED = {"basin": Basin, "global": Global, "obs": Obs, "calcsun": Calcsun, "longVt": LongVt, "netall": Netall,
              "intcp": Intcp, "albedo": Albedo, "CanopyClearing": CanopyClearing,
              "Annandale": Annandale, "walmsley_wind": WalmsleyWind,
              "NO_pbsm": NoPbsm, "pbsm": Pbsm, "ebsm": Ebsm,
              "SnobalCRHM": SnobalCRHM, "pbsmSnobal": PbsmSnobal,
              "WQ_pbsm": WQPbsm, "WQ_pbsmSnobal": WQPbsmSnobal}
XLIMIT = float(np.finfo(np.float64).max)
last_run = None                          # (Context, modules) of the latest run, for diagnostics
PASSIVE: set = set()                     # modules that declare parameters only

SNOW = ("NO_pbsm", "pbsm", "pbsmSnobal", "ebsm", "SnobalCRHM", "WQ_pbsm", "WQ_pbsmSnobal")   # write SWE
NET_SNOW = ("intcp", "CanopyClearing", "Canopy", "CanopyClearingGap")
EVAP = ("evap", "evap_Resist", "evapD", "evapX", "evapD_Resist")                   # write hru_evap

# declgetvar inputs of translated modules: (variable, modules that can provide it)
# (variations, variable, providers); variations None = all
NEEDS = {
    "calcsun": [(None, "QdflatD", ("global",)), ((3,), "QsiD_Var", ("Annandale#1",))],
    "longVt": [(None, "hru_t", ("obs",)), (None, "QdroDext", ("global",)),
               ((2,), "QsiD_Var", ("Annandale#1",))],
    "netall": [(None, "hru_t", ("obs",)), (None, "SunMax", ("global",)),
               (None, "hru_SunAct", ("calcsun", "Annandale")), (None, "Albedo", ("albedo",))],
    "intcp": [(None, "hru_rain", ("obs",))],
    "albedo": [(None, "hru_tmax", ("obs",)), (None, "QdroD", ("global",)),
               (None, "net_snow", ("intcp", "CanopyClearing", "Canopy", "CanopyClearingGap")),
               (None, "SWE", SNOW)],
    "CanopyClearing": [(None, "hru_t", ("obs",)), (None, "SolAng", ("global",)), (None, "Albedo", ("albedo",)),
                       (None, "SWE", SNOW), (None, "hru_evap", EVAP),
                       ((1, 3, 4), "QliVt_Var", ("longVt",)),
                       ((2, 3), "QsiS_Var", ("Annandale#1",)), ((4,), "QsiA_Var", ("Annandale#1",))],
    "Annandale": [(None, "hru_tmax", ("obs",)), (None, "QdroDext", ("global",))],
    "walmsley_wind": [(None, "hru_u", ("obs",))],
    "NO_pbsm": [(None, "net_snow", NET_SNOW)],
    "pbsm": [(None, "hru_t", ("obs",)), (None, "net_snow", NET_SNOW),
             ((1, 3), "hru_Uadjust", ("walmsley_wind",))],
    "ebsm": [(None, "hru_tmean", ("obs",)), (None, "QdroD", ("global",)),
             (None, "hru_SunAct", ("calcsun", "Annandale")), (None, "Albedo", ("albedo",)),
             (None, "SWE", SNOW), (None, "net_rain", NET_SNOW),
             ((1,), "Qnsn_Var", ("CanopyClearing", "Canopy", "CanopyClearingGap"))],
    "pbsmSnobal": [(None, "hru_t", ("obs",)), (None, "hru_ea", ("obs",)), (None, "net_snow", NET_SNOW),
                   ((0, 2), "hru_u", ("obs",)), ((1, 3), "hru_Uadjust", ("walmsley_wind",)),
                   (None, "SWE", ("SnobalCRHM",)), (None, "z_s", ("SnobalCRHM",)), (None, "rho", ("SnobalCRHM",))],
    "WQ_pbsm": [(None, "hru_t", ("obs",)), (None, "hru_rh", ("obs",)), (None, "hru_newsnow", ("obs",)),
                (None, "net_snow", NET_SNOW), ((0, 2), "hru_u", ("obs",)),
                ((1, 3), "hru_Uadjust", ("walmsley_wind",))],
    "WQ_pbsmSnobal": [(None, "hru_t", ("obs",)), (None, "hru_ea", ("obs",)), (None, "net_snow", NET_SNOW),
                      ((0, 2), "hru_u", ("obs",)), ((1, 3), "hru_Uadjust", ("walmsley_wind",)),
                      (None, "SWE", ("SnobalCRHM",)), (None, "z_s", ("SnobalCRHM",)),
                      (None, "rho", ("SnobalCRHM",))],
    "SnobalCRHM": [(None, "hru_t", ("obs",)), (None, "hru_ea", ("obs",)), (None, "hru_u", ("obs",)),
                   (None, "net_p", NET_SNOW), (None, "net_snow", NET_SNOW), (None, "net_rain", NET_SNOW),
                   (None, "hru_drift", ("pbsmSnobal", "WQ_pbsmSnobal")),
                   (None, "hru_subl", ("pbsmSnobal", "WQ_pbsmSnobal")), (None, "Albedo", ("albedo",)),
                   ((1,), "Qsisn_Var", ("CanopyClearing", "Canopy", "CanopyClearingGap")),
                   ((1,), "Qlisn_Var", ("CanopyClearing", "Canopy", "CanopyClearingGap")),
                   ((2, 3), "QliVt_Var", ("longVt",)), ((3,), "QsiS_Var", ("Annandale#1",))],
}


def _squeeze_params(mods) -> None:
    """CRHMmain::SqueezeParams: identical same-name parameters of different
    modules become one shared parameter, so a module that rewrites it at run
    time (pbsm: ``inhibit_evap``) is seen by the others.

    For every parameter name the modules are taken in ``Global::MapPars``
    order (by module name); each unmatched one is a root that collects later
    identical ones (same type, dimension and values).  Only the group whose
    root first reaches the largest number of matches is shared.
    """
    by_name: Dict[str, list] = {}
    for m in mods:
        for d in m.params:
            by_name.setdefault(d.name, []).append((m.name, m, d))
    for pname, ent in by_name.items():
        if len(ent) < 2:
            continue
        ent.sort(key=lambda e: e[0])
        matched = [False] * len(ent)
        groups, greatest, key = {}, 0, None
        for i, (mn, m, d) in enumerate(ent):
            if matched[i]:
                continue
            groups[i] = [i]
            cnt = 0
            a = np.asarray(m.p[pname])
            for j in range(i + 1, len(ent)):
                if matched[j]:
                    continue
                _, m2, d2 = ent[j]
                b = np.asarray(m2.p[pname])
                if d.integer == d2.integer and d.dim == d2.dim and a.shape == b.shape and np.array_equal(a, b):
                    groups[i].append(j)
                    matched[j] = True
                    cnt += 1
                    if cnt > greatest:
                        greatest, key = cnt, i
        if key is not None:
            shared = ent[key][1].p[pname]
            for j in groups[key]:
                ent[j][1].p[pname] = shared


def check_supported(prj: Project) -> List[str]:
    """Return a list of reasons the project cannot run independently (empty if it can)."""
    reasons = []
    if prj.macros:
        reasons.append("Macros section is not empty (macro interpreter not yet translated)")
    for m in prj.modules:
        if m.group_member or m.kind.lower() == "macro":
            reasons.append(f"{m.full_name}: macro/group module not yet translated")
        elif m.name not in TRANSLATED and m.name not in PASSIVE:
            reasons.append(f"{m.full_name}: module not yet translated")
        elif m.name in TRANSLATED and m.variation not in TRANSLATED[m.name].variations:
            reasons.append(f"{m.full_name}: variation not translated")
    names = {m.name for m in prj.modules} | {f"{m.name}#{m.variation}" for m in prj.modules}
    for m in prj.modules:
        for variations, var, providers in NEEDS.get(m.name, ()):
            if variations is not None and m.variation not in variations:
                continue
            if not any(pr in names for pr in providers):
                reasons.append(f"{m.full_name} needs '{var}' from one of {', '.join(providers)}; "
                               "none is in the project")
    for s in ("Initial_State", "Final_State"):
        if any(x.strip() for x in prj.sections.get(s, [])):
            reasons.append(f"{s}: state files not yet supported")
    if not prj.observation_paths():
        reasons.append("no observation files")
    return reasons


def _bind(cls, m, prj: Project, nhru: int, compat: str = "historical"):
    # instantiate first: some modules extend their parameter list by variation
    mod = cls(m.variation, None, compat=compat)
    given = {}
    for d in mod.params:
        par = prj.param(m.name, d.name)
        if par is not None:
            given[d.name] = par.as_array(1 if d.dim == "basin" else nhru, d.layers)
    mod._given = given
    mod.bind_params(nhru)
    return mod


def run_python(project, outputs: Dict[str, str] | None = None, compat: str = "historical") -> pd.DataFrame:
    """Run a fully translated project; raise UnsupportedModuleError otherwise.

    ``compat`` selects the upstream algorithm version: ``"historical"``
    (crhmcode 72c845a9, the verification reference) or ``"modern"``
    (crhmcode a41bf5af).  Only modules whose code differs between the two
    (``obs``, ``CanopyClearing``) behave differently.

    Returns one row per interval with columns ``time`` and ``var(h)`` for every
    1-D variable in ``outputs`` (default: the project's Display_Variable list).
    """
    prj = Project.read(project)
    reasons = check_supported(prj)
    if reasons:
        raise UnsupportedModuleError("Project cannot run on the independent Python engine:\n  - "
                                     + "\n  - ".join(reasons))
    return _run(prj, outputs, None, compat)


def run_forced(project, forced: Sequence[Tuple[str, np.ndarray, int, Optional[str]]],
               outputs: Dict[str, str] | None = None, compat: str = "historical") -> pd.DataFrame:
    """VERIFICATION ONLY: run the translated modules of a project, skipping the
    untranslated ones, and inject the variables those would provide.

    ``forced`` items are ``(variable, values (T, nhru), lag, module)``: before
    ``module`` runs (or at the start of the step when ``module`` is None) at
    step ``i`` the variable is set to ``values[i - lag]`` (zeros while
    ``i - lag < 0``, the upstream initial value).  ``values`` normally come from
    a C++ reference run of the same project.

    A name written ``param:<name>`` forces a *parameter* instead: upstream
    modules such as pbsm rewrite shared parameters at run time (pbsm sets the
    shared ``inhibit_evap`` to 1 while SWE > 0).  Every bound module that has
    that parameter gets ``values[i - lag]``; while ``i - lag < 0`` the project
    value is kept.
    """
    prj = Project.read(project)
    return _run(prj, outputs, list(forced), compat)


def _run(prj: Project, outputs, forced, compat: str = "historical") -> pd.DataFrame:
    obsset = ObservationSet([read_obs(o) for o in prj.observation_paths()])
    (y0, m0, d0, *_), (y1, m1, d1, *_) = prj.dates
    DTstartR, DTendR = encode_datetime(y0, m0, d0), encode_datetime(y1, m1, d1)
    # CRHMmain::RunClick checks against the first observation file only
    if DTstartR < obsset.DTstart:
        raise ValueError("Start Time before first Observation")
    if DTendR > obsset.first_Dt2:
        raise ValueError("End Time after last Observation")
    clock = Clock.for_run(obsset.first_dt, obsset.Freq, DTstartR, DTendR)
    nhru = prj.nhru
    ctx = Context(clock=clock, nhru=nhru, obsset=obsset)

    mods, names = [], []
    for m in prj.modules:
        if m.name in PASSIVE:
            continue
        if m.name not in TRANSLATED:
            if forced is None:
                raise UnsupportedModuleError(m.full_name)
            continue
        mods.append(_bind(TRANSLATED[m.name], m, prj, nhru, compat))
        names.append(m.name)
    _squeeze_params(mods)
    global last_run
    last_run = (ctx, mods)
    obs_mod = next((x for x in mods if isinstance(x, Obs)), None)
    # Global::HRU_OBS is the obs module's HRU_OBS table
    hru_obs = (obs_mod.p["HRU_OBS"].astype(int) if obs_mod is not None
               else np.tile(np.arange(1, nhru + 1), (5, 1)))

    for nm in obsset.var_source:
        row = hru_obs[hru_obs_row(nm)]
        ctx.obs[nm] = (lambda name, r: (lambda k: obsset.read(name, k.clock.DTindx, r)))(nm, row)
    funcs: Dict[int, list] = {}
    cache: Dict[str, np.ndarray] = {}
    for i, mod in enumerate(mods):
        for variations, src, fname, kind in mod.obs_functions:
            if mod.variation in variations and src in obsset:
                funcs.setdefault(i, []).append((src, fname, kind, hru_obs[hru_obs_row(src)]))
                cache[fname] = np.zeros(nhru)
                ctx.obs[fname] = (lambda f: (lambda k: cache[f]))(fname)
    forced = forced or []
    for var, _, _, _ in forced:
        if not var.startswith("param:"):
            ctx.state[var] = np.zeros(nhru)      # upstream initial value of a state variable
    for mod in mods:
        mod.init(ctx)

    def inject(step, where):
        for var, vals, lag, mod_name in forced:
            if mod_name == where:
                j = step - lag
                if var.startswith("param:"):
                    if j >= 0:
                        for m in mods:
                            if var[6:] in m.p:
                                m.p[var[6:]][...] = np.array(vals[j], float)
                    continue
                ctx.state[var] = np.array(vals[j], float) if j >= 0 else np.zeros(nhru)

    want = outputs or {v: m for m, v, _ in prj.display_variables()}
    rows = []
    for step, _ in enumerate(clock.steps()):
        D = clock.DTindx
        obsset.update_status(D)
        inject(step, None)
        day_start = D % clock.Freq == 0
        for i, mod in enumerate(mods):
            inject(step, names[i])
            if day_start:
                for src, fname, kind, row in funcs.get(i, ()):
                    if obsset.var_source[src].GoodDay:
                        cache[fname] = obsset.function(kind, src, D, row, clock.Freq)
                if mod is obs_mod:
                    mod.day_functions(ctx)
            mod.run(ctx)
        rec = {"time": iso(clock.DTnow)}
        for var in want:
            if var in ctx.state and np.ndim(ctx.state[var]) == 1:
                for h in range(len(ctx.state[var])):
                    x = float(ctx.state[var][h])
                    # CRHMmain output: a value that is not < xLimit (DBL_MAX), i.e. NaN or +inf, is written as -9999
                    rec[f"{var}({h + 1})"] = x if x < XLIMIT else -9999.0
        rows.append(rec)
    return pd.DataFrame(rows)
