"""v0.60 native CRHM runner. No substitution of scientific algorithms."""
from pathlib import Path, PureWindowsPath
import re, shutil, subprocess, tempfile, json, hashlib, os

def read_text(p):
    b=Path(p).read_bytes()
    try: return b.decode('utf-8'), 'utf-8'
    except UnicodeDecodeError: return b.decode('cp1252'), 'cp1252'

def section(lines,name):
    hits=[i for i,x in enumerate(lines) if x.strip()==name+':']
    if len(hits)!=1: raise ValueError(f'Expected one {name} section')
    i=hits[0]+1
    if not lines[i].startswith('######'): raise ValueError(f'Malformed {name}')
    j=i+1
    while j<len(lines) and not lines[j].startswith('######'): j+=1
    if j==len(lines): raise ValueError(f'Unterminated {name}')
    return i+1,j

def inspect_project(project):
    s,_=read_text(project); lines=s.splitlines()
    def get(n):
        a,b=section(lines,n); return [x.strip() for x in lines[a:b] if x.strip()]
    dims={x.split()[0]:int(x.split()[1]) for x in get('Dimensions')}
    if any(dims.get(k,0)<=0 for k in ('nhru','nlay','nobs')): raise ValueError('Invalid dimensions')
    return dict(dimensions=dims,dates=get('Dates'),modules=get('Modules'),observations=get('Observations'),macros=get('Macros'))

def inspect_obs(path):
    s,_=read_text(path); lines=s.splitlines(); i=next((i for i,x in enumerate(lines) if x.startswith('######')),None)
    if i is None or i+1>=len(lines): raise ValueError(f'No observation data: {path}')
    return dict(file=Path(path).name,header=lines[:i],first_record=lines[i+1],last_record=next(x for x in reversed(lines) if x.strip()),records=sum(bool(x.strip()) for x in lines[i+1:]))

def run_project(project, observations, executable, output_dir, *, mapping=None, extra_files=(), timeout=3600):
    project=Path(project).resolve(); exe=Path(executable).resolve(); obs=[Path(x).resolve() for x in observations]; extras=[Path(x).resolve() for x in extra_files]
    if not exe.is_file(): raise FileNotFoundError(exe)
    meta=inspect_project(project); mapping=mapping or {}; out=Path(output_dir).resolve(); out.mkdir(parents=True,exist_ok=True)
    run=Path(tempfile.mkdtemp(prefix='run_',dir=out)); s,enc=read_text(project); lines=s.splitlines(); a,b=section(lines,'Observations'); replacements=[]; used=[]
    for ref in meta['observations']:
        name=PureWindowsPath(ref.strip("'\"")).name
        candidates=[p for p in obs if p.name.casefold()==name.casefold()]
        if ref in mapping: candidates=[Path(mapping[ref]).resolve()]
        if len(candidates)!=1: raise ValueError(f'Observation {ref!r}: supply matching file or explicit mapping')
        p=candidates[0]; inspect_obs(p); dest=f'forcing_{len(used):03d}.obs'; shutil.copy2(p,run/dest); replacements.append(str(run/dest)); used.append(p)
    lines[a:b]=replacements
    for p in extras:
        dest=run/p.name
        if dest.exists(): raise ValueError(f'File collision: {p.name}')
        shutil.copy2(p,dest)
    # Native engine handles module variations, parameter arrays, observation filters and state semantics.
    staged=run/'project.prj'; staged.write_bytes(('\n'.join(lines)+'\n').encode(enc)); output=run/'output.txt'
    command=[str(exe),'-t','ISO','-f','STD','-o',str(output),str(staged)]
    manifest=dict(project=meta,observations=[inspect_obs(p) for p in used],command=command,sha256={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in [project,exe,*used,*extras]})
    (run/'manifest.json').write_text(json.dumps(manifest,indent=2))
    with (run/'stdout.log').open('w') as stdout,(run/'stderr.log').open('w') as stderr:
        result=subprocess.run(command,cwd=run,stdout=stdout,stderr=stderr,timeout=timeout)
    manifest['returncode']=result.returncode; (run/'manifest.json').write_text(json.dumps(manifest,indent=2))
    if result.returncode or not output.is_file() or output.stat().st_size==0: raise RuntimeError(f'Native run failed; inspect {run}/stdout.log and stderr.log')
    with output.open(errors='replace') as f:
        header=f.readline(); units=f.readline(); first=f.readline()
    if not first.strip(): raise RuntimeError(f'No simulation records: {run}')
    return run
