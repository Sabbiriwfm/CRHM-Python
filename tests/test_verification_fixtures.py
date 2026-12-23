"""Translated radiation modules vs full-precision C++ CRHM reference output.

Fixtures in tests/data were produced by verification/verify_radiation.py and
verification/make_fixtures.py from crhmcode 72c845a9 (historical reference engine, output precision 17).
"""
import json
import platform
from pathlib import Path

import numpy as np
import pytest

from crhmpy.engine import run_python
from forced import run_forced

DATA = Path(__file__).parent / "data"
CASES = sorted(p for p in DATA.iterdir() if (p / "case.json").exists())
TOL = 1e-12

# The references were made with glibc. Other C libraries (Windows, macOS) round exp, log and pow
# differently in the last bit, and Snobal's adaptive time step and layer thresholds amplify that
# difference: a thin layer can melt out one step earlier or later, so single values can differ a lot
# while the run as a whole agrees. There, and for Snobal projects only, the test limits how many
# values differ noticeably. The limits come from runs with exp, log, pow etc. perturbed by one unit
# in the last place (at most 4.5 % of a variable's values beyond 1e-6). With glibc, and for projects
# without Snobal on any system, TOL applies to every value.
GLIBC = platform.libc_ver()[0] == "glibc"
OTHER_LIBC_TOL = 1e-6            # noticeable difference, relative to the variable's largest value
OTHER_LIBC_MAX_FRACTION = 0.05   # share of a variable's values that may differ by more than that


@pytest.mark.parametrize("case_dir", CASES, ids=[c.name for c in CASES])
def test_matches_cxx_reference(case_dir):
    meta = json.loads((case_dir / "case.json").read_text())
    ref = dict(np.load(case_dir / "reference.npz"))
    times = list(ref.pop("times"))
    from crhmpy.core.project import Project
    from crhmpy.engine import check_supported
    project = Project.read(case_dir / "project.prj")
    strict = GLIBC or not any(m.name == "SnobalCRHM" for m in project.modules)
    # forced inputs, or untranslated modules after the chain (e.g. evap/Soil in C1, C8): run_forced
    # runs the translated modules and skips the rest; an empty forcing list means no injected input
    if meta.get("forced_inputs") or (meta.get("forced_inputs") is not None
                                     and check_supported(project)):
        from crhmpy.engine import run_forced as run_forced_engine
        forced = [(v, ref[v], lag, mod) for v, lag, mod in meta.get("forced_inputs", [])]
        df = run_forced_engine(case_dir / "project.prj", forced, compat=meta.get("compat", "historical"))
        assert list(df["time"][:len(times)]) == times
        res = {k: df[[f"{k}({h + 1})" for h in range(ref[k].shape[1])]].to_numpy()[:len(times)]
               for k in meta["compare"]}
    elif meta["independent"]:
        df = run_python(case_dir / "project.prj", compat=meta.get("compat", "historical"))
        assert list(df["time"][:len(times)]) == times
        res = {k: df[[f"{k}({h + 1})" for h in range(ref[k].shape[1])]].to_numpy()[:len(times)]
               for k in meta["compare"]}
    else:
        _, res = run_forced(case_dir / "project.prj", ref, meta["modules"], meta["forced"], meta["compare"])
    for k in meta["compare"]:
        a, b = ref[k], res[k]
        assert np.array_equal(np.isnan(a), np.isnan(b)), f"{meta['name']}:{k} NaN pattern differs"
        a, b = np.nan_to_num(a), np.nan_to_num(b)
        rel = np.abs(a - b) / np.maximum(np.abs(a), 1e-300)
        bad = (rel > TOL) & (np.abs(a - b) > 1e-12)
        if strict:
            assert not bad.any(), f"{meta['name']}:{k} max rel {rel.max():.3e}"
        else:
            scaled = np.abs(a - b) / max(np.abs(a).max(), 1e-300)
            share = (scaled > OTHER_LIBC_TOL).mean()
            assert not bad.any() or share <= OTHER_LIBC_MAX_FRACTION, \
                f"{meta['name']}:{k} {share:.2%} of values differ noticeably, max {scaled.max():.3e} of the largest value"
