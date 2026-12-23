"""v1.15 release candidate: native backend and explicitly restricted Python helpers."""
from pathlib import Path
import subprocess, os, shutil, zipfile, hashlib
import numpy as np
from crhm_verify import restore, compare, Muskingum, COMMITS
from crhm_runner import run_project, inspect_project

class Clark(Muskingum):
    """Archived ClassClark fixed lag/storage, zero state, nonnegative coefficients."""
    def __init__(self,k,lag,freq):
        super().__init__(k,0,lag,freq)
        self.c1=self.c0.copy()


def prepare_native(base='/content/crhm_build', jobs=2):
    """Build pinned modern source; requires git, cmake, compiler and Boost headers."""
    base=Path(base).resolve(); base.mkdir(parents=True,exist_ok=True)
    repo=base/'modern'; commit=COMMITS['modern']
    if not repo.exists():
        subprocess.run(['git','init',str(repo)],check=True)
        subprocess.run(['git','-C',str(repo),'remote','add','origin','https://github.com/srlabUsask/crhmcode.git'],check=True)
    def git(*args): return subprocess.check_output(['git','-C',str(repo),*args],text=True).strip()
    try: head=git('rev-parse','HEAD')
    except subprocess.CalledProcessError: head=None
    if git('status','--porcelain'): raise RuntimeError('Dirty source checkout; use a fresh build directory')
    if head!=commit:
        subprocess.run(['git','-C',str(repo),'fetch','--depth=1','origin',commit],check=True)
        subprocess.run(['git','-C',str(repo),'checkout','--detach',commit],check=True)
    subprocess.run(['git','-C',str(repo),'submodule','update','--init','--recursive'],check=True)
    src=repo/'crhmcode/src'; build=base/'build'; log=base/'build.log'
    with log.open('w') as f:
        for cmd in (['cmake','-S',str(src),'-B',str(build),'-DCMAKE_BUILD_TYPE=Release'],['cmake','--build',str(build),'--parallel',str(jobs)]):
            r=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT)
            if r.returncode: raise RuntimeError(f'Build failed; see {log}')
    exe=build/'crhm'; subprocess.run([str(exe),'-h'],check=True)
    return exe


def run_inputs(project, observations, executable, output_dir='runs', **kwargs):
    """Only explicit or exact-name mappings; single-file mapping is opt-in."""
    return run_project(project,observations,executable,output_dir,**kwargs)


def benchmark_archive(archive, directory):
    """Extract only named benchmark members, verify executable against archived manifest."""
    import json
    directory=Path(directory).resolve(); directory.mkdir(parents=True,exist_ok=True)
    names=['executable/crhm','inputs/badlake_original.prj','inputs/badlake.obs','reference/badlake_output.txt','reports/manifest.json']
    with zipfile.ZipFile(archive) as z:
        for name in names:
            dest=directory/name; dest.parent.mkdir(parents=True,exist_ok=True)
            with z.open(name) as src,dest.open('wb') as out: shutil.copyfileobj(src,out)
    exe=directory/names[0]; meta=json.loads((directory/names[-1]).read_text())
    if hashlib.sha256(exe.read_bytes()).hexdigest()!=meta['executable_sha256']: raise ValueError('Executable hash mismatch')
    exe.chmod(0o755)
    return exe,directory/names[1],directory/names[2],directory/names[3]
