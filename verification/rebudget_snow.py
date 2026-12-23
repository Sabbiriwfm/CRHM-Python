"""Recompute the snow mass-balance residuals of an existing verify_snow JSON from the C++ outputs.

Valid only for cases that passed bit-identically (``passed`` and 100 % identical values): the
Python outputs equal the C++ outputs, so the Python residuals equal the C++ residuals.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from reference import read_output  # noqa: E402
from snow_cases import build_snow_cases  # noqa: E402
from verify_snow import budget_summary, budgets  # noqa: E402
from crhmpy.core.project import Project  # noqa: E402


def main(upstream, work, compat):
    work = Path(work)
    js = work / f"snow_verification_{compat}.json"
    res = json.loads(js.read_text())
    for case in build_snow_cases(Path(upstream), work):
        r = res.get(case.name)
        if r is None:
            continue
        exact = all(v["exact"] == 1.0 for v in r["variables"].values())
        _, ref, _ = read_output(work / f"{case.name}_{compat}.txt")
        prj = Project.read(case.prj)
        ha = prj.param("basin", "hru_area") or prj.param("Shared", "hru_area")
        ba = prj.param("basin", "basin_area") or prj.param("Shared", "basin_area")
        ha = ha.as_array(prj.nhru, 1).ravel()
        hb = ha / ha.sum()                      # basin module: basin_area := sum(hru_area) when they differ
        bud = {}
        for kind in case.budgets:
            for k, v in budgets(kind, ref, hb).items():
                bud[k] = budget_summary(v, v if exact else None, ref)
        r["budgets"] = bud
        r["budgets_note"] = ("Python residual equals the C++ residual: outputs bit-identical" if exact
                             else "Python residual not recomputed")
        print(case.name, {k: round(v["cxx_max_abs"], 6) for k, v in bud.items()})
    js.write_text(json.dumps(res, indent=2))


if __name__ == "__main__":
    main(*sys.argv[1:4])
