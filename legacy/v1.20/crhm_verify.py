"""Source audit and restricted fixed-lag Muskingum port; GPL-3.0 source-derived code."""
from pathlib import Path
import subprocess, hashlib, re, csv, tempfile, shutil, json
import numpy as np
import pandas as pd
COMMITS={'historical':'72c845a90a506c0a51b52d3d424f7cb976abe552','modern':'a41bf5afd82c9df43e7bf7d845b3f0c28c9708f8'}
URL='https://github.com/srlabUsask/crhmcode.git'
def restore(base):
    base=Path(base); base.mkdir(parents=True,exist_ok=True); roots={}
    for label,commit in COMMITS.items():
        p=base/label
        if not p.exists():
            p.mkdir(); subprocess.run(['git','init',str(p)],check=True)
            subprocess.run(['git','-C',str(p),'remote','add','origin',URL],check=True)
        def git(*args): return subprocess.check_output(['git','-C',str(p),*args],text=True).strip()
        try: head=git('rev-parse','HEAD')
        except subprocess.CalledProcessError: head=None
        if head!=commit:
            if head and git('status','--porcelain'): raise RuntimeError(f'Dirty checkout: {p}')
            subprocess.run(['git','-C',str(p),'fetch','--depth=1','origin',commit],check=True)
            subprocess.run(['git','-C',str(p),'checkout','--detach',commit],check=True)
        if git('rev-parse','HEAD')!=commit or git('status','--porcelain'): raise RuntimeError(f'Unverified checkout: {p}')
        roots[label]=p/'crhmcode/src'
    return roots

def audit(roots,out):
    out=Path(out); out.mkdir(parents=True,exist_ok=True); rows=[]; deps=[]
    for label,root in roots.items():
        root=Path(root)
        if not root.is_dir(): raise FileNotFoundError(root)
        for p in sorted(root.rglob('*')):
            if p.suffix not in ('.cpp','.h') or 'libs' in p.relative_to(root).parts: continue
            b=p.read_bytes(); rel=str(p.relative_to(root)); rows.append((label,rel,hashlib.sha256(b).hexdigest()))
            for i,line in enumerate(b.decode(errors='replace').splitlines(),1):
                if re.search(r'\b(decl\w+|denitrification|nitrification|mineralisation|mineralization|WQ_Soil_BGC)\b',line,re.I): deps.append((label,rel,i,line.strip()))
    a=pd.DataFrame(rows,columns=['version','path','sha256']); a.to_csv(out/'source_inventory.csv',index=False)
    pd.DataFrame(deps,columns=['version','path','line','source']).to_csv(out/'dependency_candidates.csv',index=False)
    if set(roots)==set(COMMITS):
        a.pivot(index='path',columns='version',values='sha256').to_csv(out/'source_comparison.csv')
    return a

class Muskingum:
    """Fixed lag, zero initial conditions, stable nonnegative coefficient domain only.
    Source: historical core/ClassModule/ClassMuskingum.cpp constructor, DoMuskingum, Left.
    No ChangeLag, dynamic K, network routing or nutrient module implementation."""
    def __init__(self,k,x,lag,freq):
        self.k,self.x,self.lag=np.broadcast_arrays(np.atleast_1d(np.asarray(k,float)),np.asarray(x,float),np.asarray(lag,float))
        if self.k.ndim!=1 or not isinstance(freq,int) or freq<=0 or not np.isfinite([self.k,self.x,self.lag]).all() or (self.k<=0).any() or (self.x<0).any() or (self.x>.5).any() or (self.lag<0).any(): raise ValueError('Invalid routing parameters')
        dt=1/freq; den=2*self.k*(1-self.x)+dt
        self.c0=(dt-2*self.k*self.x)/den; self.c1=(dt+2*self.k*self.x)/den; self.c2=(2*self.k*(1-self.x)-dt)/den
        if min(self.c0.min(),self.c2.min())<0: raise ValueError('Outside stable nonnegative coefficient domain')
        self.n=len(self.k); self.buf=[np.zeros(int(l/24*freq+1.1)) for l in self.lag]; self.pos=np.zeros(self.n,int); self.lastin=np.zeros(self.n); self.lastout=np.zeros(self.n)
    def step(self,q):
        q=np.asarray(q,float)
        if q.shape!=(self.n,) or not np.isfinite(q).all() or (q<0).any(): raise ValueError('Invalid inflow')
        for i,b in enumerate(self.buf):
            b[self.pos[i]]=q[i]; self.pos[i]=(self.pos[i]+1)%len(b)
            v=b[self.pos[i]]; self.lastout[i]=self.c0[i]*v+self.c1[i]*self.lastin[i]+self.c2[i]*self.lastout[i]; self.lastin[i]=v
        return self.lastout.copy()
    def left(self):
        return np.array([sum(b[(self.pos[i]+j)%len(b)] for j in range(1,len(b))) for i,b in enumerate(self.buf)])+(self.c1*self.lastin+self.c2*self.lastout)/(1-self.c2)

def compare(reference,candidate,atol=1e-8,rtol=1e-7):
    def read(p):
        with open(p) as f: names=f.readline().split(); units=f.readline().split()
        if len(names)!=len(units) or len(set(names))!=len(names): raise ValueError('Invalid header')
        a=pd.read_csv(p,sep=r'\s+',skiprows=[1]); t=pd.to_datetime(a.iloc[:,0],errors='raise')
        if not len(a) or t.isna().any() or t.duplicated().any() or not t.is_monotonic_increasing: raise ValueError('Invalid timestamps')
        return names,units,t,a.iloc[:,1:].apply(pd.to_numeric,errors='raise').to_numpy()
    n,u,t,a=read(reference); m,v,s,b=read(candidate)
    if n!=m or u!=v or not t.equals(s): raise ValueError('Schema, units or timestamp mismatch')
    if not np.isfinite(a).all() or not np.isfinite(b).all(): raise ValueError('Nonfinite output')
    return pd.DataFrame({'variable':n[1:],'max_abs_error':np.max(abs(a-b),axis=0),'pass':np.isclose(a,b,atol=atol,rtol=rtol).all(axis=0)})
