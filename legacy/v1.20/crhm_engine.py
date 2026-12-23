"""v0.70 development: strict experimental Python engine, not a native CRHM port."""
from pathlib import Path
import numpy as np
import pandas as pd
import re
from crhm_runner import inspect_project, read_text, section, run_project

MODULES=['basin','global','obs','PySnow','PySoil','PyRoute']

def observations(path):
    lines=read_text(path)[0].splitlines(); i=next(j for j,s in enumerate(lines) if s.startswith('######'))
    cols=[]; units={}
    for line in lines[1:i]:
        if not line.strip(): continue
        m=re.fullmatch(r'\s*(\w+)\s+(\d+)\s+\((.*)\)\s*',line)
        if not m: raise ValueError('Unsupported observation declaration/filter: '+line)
        name,n,unit=m.groups()
        for k in range(1,int(n)+1):
            col=f'{name}({k})'
            if col in units: raise ValueError('Duplicate observation '+col)
            cols.append(col); units[col]=unit
    rows=[]; times=[]
    for line in lines[i+1:]:
        if not line.strip(): continue
        v=line.split()
        if len(v)!=5+len(cols): raise ValueError('Only five-field calendar timestamps supported')
        y,m,d,h,minute=map(int,v[:5]);
        if not 0<=h<=24 or not 0<=minute<60 or (h==24 and minute): raise ValueError('Invalid clock')
        times.append(pd.Timestamp(y,m,d)+pd.Timedelta(hours=h,minutes=minute)); rows.append(list(map(float,v[5:])))
    df=pd.DataFrame(rows,index=pd.DatetimeIndex(times,name='time'),columns=cols)
    if len(df)<2 or not df.index.is_monotonic_increasing or df.index.has_duplicates: raise ValueError('Invalid time axis')
    delta=np.diff(df.index.asi8)
    if not np.all(delta==delta[0]): raise ValueError('Irregular observations; no silent filling')
    if not np.isfinite(df.to_numpy()).all() or (df.to_numpy()<=-999).any(): raise ValueError('Missing/nonfinite observations')
    return df,units,delta[0]/3.6e12

def parameters(project):
    lines=read_text(project)[0].splitlines(); a,b=section(lines,'Parameters'); result={}; key=None
    for line in lines[a:b]:
        if not line.strip(): continue
        m=re.match(r'^([A-Za-z_]\w*)\s+([A-Za-z_]\w*)\s*(?:<[^>]*>)?\s*$',line)
        if m:
            key=m.group(2)
            if key in result: raise ValueError('Ambiguous parameter '+key)
            result[key]=[]
        elif key is not None: result[key].extend(line.split())
        else: raise ValueError('Invalid parameter block')
    return result

def run_python(project,obs,output):
    meta=inspect_project(project); modules=[x.split()[0] for x in meta['modules']]
    if modules!=MODULES or meta['macros']: raise NotImplementedError('Python backend supports only explicit experimental sequence '+str(MODULES)+'; received '+str(modules)+'. Use native backend for original CRHM projects.')
    if len(meta['observations'])!=1: raise NotImplementedError('Experimental backend requires one observation file')
    # Do not ignore restart requests.
    lines=read_text(project)[0].splitlines()
    for name in ('Initial_State','Final_State'):
        if name+':' in lines:
            a,b=section(lines,name)
            if any(x.strip() for x in lines[a:b]): raise NotImplementedError('State file requested: '+name)
    n=meta['dimensions']['nhru']; p=parameters(project); df,units,dt=observations(obs)
    def arr(key):
        if key not in p: raise ValueError('Missing parameter '+key)
        x=np.asarray(p[key],float)
        if x.size==1: x=np.repeat(x,n)
        if x.shape!=(n,) or not np.isfinite(x).all(): raise ValueError('Invalid shape/value '+key)
        return x
    area=arr('hru_area'); cap=arr('py_capacity'); w=arr('py_initial_soil'); snow=arr('py_initial_swe'); dd=arr('py_degree_day'); rate=arr('py_drain_per_hour'); station=arr('py_station'); dest=arr('py_destination')
    if np.any(area<=0) or any(np.any(x<0) for x in (cap,w,snow,dd,rate)) or np.any(w>cap): raise ValueError('Invalid storage/area/rate')
    if np.any(station!=station.astype(int)) or np.any(station<1) or np.any(dest!=dest.astype(int)) or np.any((dest<0)|(dest>n)|(dest==np.arange(1,n+1))): raise ValueError('Invalid mapping')
    station=station.astype(int); dest=dest.astype(int)-1
    for i in range(n):
        seen=set(); j=i
        while j>=0:
            if j in seen: raise ValueError('Routing cycle')
            seen.add(j); j=dest[j]
    tc=[f't({i})' for i in station]; pc=[f'p({i})' for i in station]
    if any(units.get(c)!='C' for c in tc) or any(units.get(c)!='mm/int' for c in pc): raise ValueError('Required units: t(C), p(mm/int)')
    start,end=[pd.Timestamp(*map(int,x.split())) for x in meta['dates']]
    expected=pd.date_range(start+pd.Timedelta(hours=dt),end,freq=pd.Timedelta(hours=dt))
    if not len(expected) or expected[-1]!=end or not expected.isin(df.index).all(): raise ValueError('Incomplete simulation coverage')
    df=df.loc[expected]; P=df[pc].to_numpy(); T=df[tc].to_numpy()
    if (P<0).any(): raise ValueError('Negative precipitation')
    factor=area*1000; pending=np.zeros(n); rows=[]
    for time,rain,temp in zip(expected,P,T):
        before=np.dot(w+snow,factor)+pending.sum(); solid=np.where(temp<0,rain,0); snow+=solid
        melt=np.minimum(snow,np.maximum(temp,0)*dd*dt/24); snow-=melt
        w+=rain-solid+melt+pending/factor; q=np.maximum(w-cap,0); w-=q
        drain=w*(-np.expm1(-rate*dt)); w-=drain; q=(q+drain)*factor
        pending=np.zeros(n); mask=dest>=0; np.add.at(pending,dest[mask],q[mask]); out=q[~mask].sum()
        err=before+np.dot(rain,factor)-out-np.dot(w+snow,factor)-pending.sum()
        if abs(err)>1e-8+1e-12*max(before,np.dot(rain,factor)): raise ArithmeticError('Water balance failed')
        rows.append([time,out/(dt*3600),np.average(snow,weights=area),np.average(w,weights=area),pending.sum(),err])
    result=pd.DataFrame(rows,columns=['time','discharge_m3_s','SWE_mm','soil_mm','routing_storage_m3','water_error_m3']); result.to_csv(output,index=False); return result
