"""Native-backed CRHM application. Only run trusted projects and executables."""
from pathlib import Path
import subprocess, shutil, csv, json, zipfile, tempfile
import pandas as pd
import numpy as np
from crhm_runner import inspect_project, inspect_obs, run_project
from crhm_release import prepare_native

def validate(project, observations):
    from pathlib import PureWindowsPath
    meta=inspect_project(project); obs=list(map(Path,observations)); refs=meta['observations']; mapping={}
    if len(refs)==1 and len(obs)==1: mapping[refs[0]]=obs[0]
    else:
        for ref in refs:
            matches=[p for p in obs if p.name.casefold()==PureWindowsPath(ref.strip('\'"')).name.casefold()]
            if len(matches)!=1: raise ValueError(f'Expected exactly one observation for {ref}')
            mapping[ref]=matches[0]
    if not refs: raise ValueError('No observation references; unsupported by this interface')
    return meta, mapping, [inspect_obs(p) for p in obs]

def read_output(path):
    with Path(path).open() as f:
        header=f.readline().rstrip('\r\n').split('\t'); units=f.readline().rstrip('\r\n').split('\t')
        if len(header)==1: header=header[0].split(); units=units[0].split()
        if len(header)!=len(units) or len(set(header))!=len(header) or len(header)<2: raise ValueError('Unsupported or ambiguous output header')
        rows=[]
        for i,line in enumerate(f,3):
            if not line.strip(): continue
            fields=line.split()
            if len(fields)!=len(header): raise ValueError(f'Output row {i}: wrong column count')
            rows.append(fields)
    if not rows: raise ValueError('Empty output')
    df=pd.DataFrame(rows,columns=header); df[header[0]]=pd.to_datetime(df[header[0]],errors='raise')
    if df[header[0]].duplicated().any() or not df[header[0]].is_monotonic_increasing: raise ValueError('Invalid output time sequence')
    for c in header[1:]: df[c]=pd.to_numeric(df[c],errors='raise')
    return df,dict(zip(header[1:],units[1:]))

def export_results(run, plot_limit=12):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    run=Path(run); df,units=read_output(run/'output.txt'); cols=list(units)
    df.to_csv(run/'results.csv',index=False)
    values=df[cols].replace([np.inf,-np.inf],np.nan)
    stats=values.describe().T; stats['unit']=pd.Series(units); stats['nonfinite_or_missing']=values.isna().sum(); stats.to_csv(run/'statistics.csv')
    with pd.ExcelWriter(run/'results.xlsx',engine='openpyxl') as writer:
        stats.to_excel(writer,sheet_name='Statistics'); pd.DataFrame({'variable':cols,'unit':list(units.values())}).to_excel(writer,sheet_name='Units',index=False)
        # Split Excel output to respect worksheet limits.
        for r,start in enumerate(range(0,len(df),1048575)):
            for c,offset in enumerate(range(0,len(cols),16383)):
                df.iloc[start:start+1048575][[df.columns[0]]+cols[offset:offset+16383]].to_excel(writer,sheet_name=f'Data_{r+1}_{c+1}',index=False)
    plots=run/'plots'; plots.mkdir(exist_ok=True)
    for i,c in enumerate(cols[:plot_limit]):
        fig,ax=plt.subplots(figsize=(10,3)); ax.plot(df.iloc[:,0],values[c],lw=.8); ax.set(title=c,ylabel=units[c],xlabel='Time'); fig.tight_layout(); fig.savefig(plots/f'{i+1:03d}.png',dpi=150); plt.close(fig)
    return df,stats

def execute(project, observations, executable, output_dir, extras=(), timeout=3600):
    meta,mapping,_=validate(project,observations)
    run=run_project(project,observations,executable,output_dir,mapping=mapping,extra_files=extras,timeout=timeout)
    df,stats=export_results(run)
    archive=shutil.make_archive(str(run),'zip',run)
    return run,Path(archive),df,stats

def install_colab():
    subprocess.run(['apt-get','update','-qq'],check=True)
    subprocess.run(['apt-get','install','-y','git','cmake','build-essential','libboost-all-dev','libfmt-dev','libspdlog-dev'],check=True)

def restore_benchmark_exe(archive,dest):
    import hashlib
    dest=Path(dest); dest.parent.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(archive) as z:
        meta=json.loads(z.read('reports/manifest.json')); data=z.read('executable/crhm')
    if hashlib.sha256(data).hexdigest()!=meta['executable_sha256']: raise ValueError('Benchmark executable checksum mismatch')
    dest.write_bytes(data); dest.chmod(0o755)
    return dest
