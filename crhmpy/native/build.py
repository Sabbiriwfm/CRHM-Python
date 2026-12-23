"""Fetch and compile pinned upstream CRHM (crhmcode) sources."""
from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

URL = "https://github.com/srlabUsask/crhmcode.git"
COMMITS = {
    "historical": "72c845a90a506c0a51b52d3d424f7cb976abe552",  # 2021-12-13
    "modern": "a41bf5afd82c9df43e7bf7d845b3f0c28c9708f8",      # 2026-07-07
}
SPDLOG_INCLUDE = "crhmcode/src/libs/spdlog/include"


def _git(repo: Path, *args: str) -> str:
    return subprocess.check_output(["git", "-C", str(repo), *args], text=True).strip()


def checkout(base: Path, which: str) -> Path:
    """Shallow, verified checkout of a pinned commit (with spdlog submodule)."""
    commit = COMMITS[which]
    repo = Path(base) / which
    if not (repo / ".git").exists():
        repo.mkdir(parents=True, exist_ok=True)
        subprocess.run(["git", "init", "-q", str(repo)], check=True)
        subprocess.run(["git", "-C", str(repo), "remote", "add", "origin", URL], check=True)
    try:
        head = _git(repo, "rev-parse", "HEAD")
    except subprocess.CalledProcessError:
        head = None
    if head != commit:
        subprocess.run(["git", "-C", str(repo), "fetch", "-q", "--depth=1", "origin", commit], check=True)
        subprocess.run(["git", "-C", str(repo), "checkout", "-q", "--detach", commit], check=True)
    if _git(repo, "rev-parse", "HEAD") != commit:
        raise RuntimeError(f"Checkout of {commit} failed")
    if which == "modern":
        subprocess.run(["git", "-C", str(repo), "submodule", "update", "--init", "--depth=1",
                        "crhmcode/src/libs/spdlog"], check=True)
    return repo


def build_engine(base="crhm_build", which: str = "historical", precision: int = 7, jobs: int = 2) -> Path:
    """Build the native engine; return the executable path.

    Requirements: git, a C++14 compiler, make/cmake and Boost headers
    (Debian/Ubuntu/Colab: ``apt-get install -y build-essential cmake libboost-dev``).
    ``precision`` other than 7 copies the sources and changes only the output
    precision in ``core/ReportStream.cpp``.
    """
    base = Path(base).resolve()
    src_repo = checkout(base, which)
    if which == "historical":
        # spdlog headers are taken from the modern commit's pinned submodule
        modern = checkout(base, "modern")
    work = base / f"{which}_p{precision}"
    exe = work / ("crhmcode/crhm" if which == "historical" else "build/crhm")
    if exe.exists():
        return exe
    if work.exists():
        shutil.rmtree(work)
    shutil.copytree(src_repo, work, ignore=shutil.ignore_patterns(".git"))
    if precision != 7:
        rs = work / ("crhmcode/src/core/ReportStream.cpp" if which == "modern" else
                     "crhmcode/src/core/CRHMmain/ReportStream.cpp")
        if not rs.exists():
            rs = next((work / "crhmcode/src").rglob("ReportStream.cpp"))
        text = rs.read_text(encoding="latin-1")
        if "prec = 7;" not in text:
            raise RuntimeError("Unexpected ReportStream.cpp; refusing to patch")
        rs.write_text(text.replace("prec = 7;", f"prec = {int(precision)};"), encoding="latin-1")
    log = work / "build.log"
    env = dict(os.environ)
    with log.open("w") as f:
        if which == "modern":
            cmds = [["cmake", "-S", str(work / "crhmcode/src"), "-B", str(work / "build"),
                     "-DCMAKE_BUILD_TYPE=Release"],
                    ["cmake", "--build", str(work / "build"), "--parallel", str(jobs)]]
            cwd = work
        else:
            env["CPATH"] = str(modern / SPDLOG_INCLUDE)
            (work / "crhmcode/crhm").unlink(missing_ok=True)   # never use the committed binary
            cmds = [["make", f"-j{jobs}", "BOOST=/usr/include"]]
            cwd = work / "crhmcode"
        for cmd in cmds:
            r = subprocess.run(cmd, cwd=cwd, env=env, stdout=f, stderr=subprocess.STDOUT)
            if r.returncode:
                raise RuntimeError(f"Build failed; see {log}")
    if not exe.is_file() or not os.access(exe, os.X_OK):
        raise RuntimeError(f"Build finished without executable {exe}; see {log}")
    return exe
