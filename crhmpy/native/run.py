"""Run a CRHM project on the native engine in an isolated directory."""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path, PureWindowsPath
from typing import Dict, Optional, Sequence

import numpy as np
import pandas as pd

from ..core.project import Project


def _sha(p: Path) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def run_project(project, observations: Sequence, executable, output_dir, *,
                mapping: Optional[Dict[str, str]] = None, extra_files: Sequence = (),
                timeout: int = 3600) -> Path:
    """Stage project + observation files, rewrite observation paths, run, return run dir.

    Observation references are matched to supplied files by explicit ``mapping``
    or by exact (case-insensitive) basename; anything else is an error.
    """
    project = Path(project).resolve()
    exe = Path(executable).resolve()
    if not exe.is_file():
        raise FileNotFoundError(exe)
    obs = [Path(x).resolve() for x in observations]
    prj = Project.read(project)
    out = Path(output_dir).resolve()
    out.mkdir(parents=True, exist_ok=True)
    run = Path(tempfile.mkdtemp(prefix="run_", dir=out))
    mapping = mapping or {}
    staged = []
    for k, ref in enumerate(prj.observations):
        if ref in mapping:
            src = Path(mapping[ref]).resolve()
        else:
            name = PureWindowsPath(ref.strip("'\"")).name.casefold()
            hits = [p for p in obs if p.name.casefold() == name]
            if len(hits) != 1:
                raise ValueError(f"Observation {ref!r}: supply exactly one file with that name or a mapping")
            src = hits[0]
        dest = run / f"forcing_{k:03d}.obs"
        shutil.copy2(src, dest)
        staged.append((ref, src, dest))
    prj.set_section("Observations", [str(d) for _, _, d in staged])
    for p in map(Path, extra_files):
        dest = run / p.name
        if dest.exists():
            raise ValueError(f"File collision: {p.name}")
        shutil.copy2(p, dest)
    prj_staged = run / "project.prj"
    prj.write(prj_staged)
    output = run / "output.txt"
    command = [str(exe), "-t", "ISO", "-f", "STD", "-o", str(output), str(prj_staged)]
    manifest = dict(project=str(project), command=command,
                    observations=[dict(reference=r, file=str(s)) for r, s, _ in staged],
                    sha256={str(p): _sha(p) for p in [project, exe, *[s for _, s, _ in staged]]})
    env = dict(os.environ, TZ="UTC")
    with (run / "stdout.log").open("w") as so, (run / "stderr.log").open("w") as se:
        r = subprocess.run(command, cwd=run, stdout=so, stderr=se, timeout=timeout, env=env)
    manifest["returncode"] = r.returncode
    (run / "manifest.json").write_text(json.dumps(manifest, indent=2))
    if r.returncode or not output.is_file() or output.stat().st_size == 0:
        raise RuntimeError(f"Native run failed; inspect {run}/stdout.log")
    return run


def read_output(path):
    """Read a CRHM STD output file into a DataFrame (+ units).

    Columns are tab separated (``-d`` changes this upstream; only TAB is
    accepted here).  Text is decoded as CP1252 because upstream unit strings
    contain non-UTF-8 bytes.
    """
    raw = Path(path).read_bytes().decode("cp1252", errors="replace").splitlines()
    if len(raw) < 3:
        raise ValueError("Empty output")
    header = raw[0].split("\t")
    units = raw[1].split("\t")
    if len(header) != len(units) or len(set(header)) != len(header) or len(header) < 2:
        raise ValueError("Unsupported or ambiguous output header")
    rows = [ln.split("\t") for ln in raw[2:] if ln.strip()]
    bad = [i for i, r in enumerate(rows, 3) if len(r) != len(header)]
    if bad:
        raise ValueError(f"Output row {bad[0]}: wrong column count")
    df = pd.DataFrame(rows, columns=header)
    df[header[0]] = pd.to_datetime(df[header[0]], errors="raise")
    if df[header[0]].duplicated().any() or not df[header[0]].is_monotonic_increasing:
        raise ValueError("Invalid output time sequence")
    for c in header[1:]:
        df[c] = pd.to_numeric(df[c], errors="raise").astype(np.float64)
    return df, dict(zip(header[1:], units[1:]))
