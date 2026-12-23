"""v0.80 experimental process engine. Not a source-equivalent CRHM port.
All depths mm, masses kg/km2, area km2, rates per hour unless specified.
"""
import numpy as np
import pandas as pd
from crhm_engine import observations, parameters
from crhm_runner import inspect_project, read_text, section
from experimental_v050 import withdraw, route44

MODULES=['basin','global','obs','PyCanopy','PyEnergySnow','PyLayerSoil','PyNutrients','PyRoute']

def simulate(area, dest, P, T, R, PET, p, dt):
    area=np.asarray(area,float); n=len(area); dest=np.asarray(dest)
    P,T,R,PET=[np.asarray(x,float) for x in (P,T,R,PET)]
    if not np.isfinite(dt) or dt<=0 or not np.isfinite(area).all() or (area<=0).any(): raise ValueError('Invalid area or timestep')
    if P.ndim!=2 or P.shape[1]!=n or any(x.shape!=P.shape or not np.isfinite(x).all() for x in (P,T,R,PET)) or any((x<0).any() for x in (P,R,PET)): raise ValueError('Invalid forcing')
    if dest.shape!=(n,) or not np.issubdtype(dest.dtype,np.integer) or ((dest< -1)|(dest>=n)).any(): raise ValueError('Invalid routing')
    for i in range(n):
        seen=set(); j=i
        while j>=0:
            if j in seen: raise ValueError('Routing cycle')
            seen.add(j); j=dest[j]
    def a(k):
        x=np.broadcast_to(np.asarray(p[k],float),(n,)).copy()
        if not np.isfinite(x).all() or (x<0).any(): raise ValueError(k)
        return x
    keys='canopy_cap upper_cap lower_cap gw_cap infiltration frozen_fraction percolation recharge baseflow degree_day radiation_eff mineralization nitrification denitrification dop_decay sorption release settling oxygen'.split()
    v={k:a(k) for k in keys}; c=v
    if (c['frozen_fraction']>1).any() or (c['radiation_eff']>1).any() or (c['oxygen']>1).any(): raise ValueError('Fractions must be 0–1')
    conc=np.stack([a('conc_'+k) for k in ('NO3','NH4','DON','SRP','DOP','PP')],axis=1)
    # Explicit zero initial state; nonzero initial states not supported in this checkpoint.
    w=np.zeros((5,n)); m=np.zeros((5,n,6)); sed=np.zeros((n,2)); pending=np.zeros(n); pm=np.zeros((n,6)); factor=area*1000; rows=[]
    def totals():
        mass=((m.sum(axis=0))*area[:,None]).sum(axis=0)+pm.sum(axis=0)
        return np.array([np.sum(w*factor)+pending.sum(),mass[:3].sum(),mass[3:].sum()+np.sum(sed*area[:,None])])
    def take(i,q):
        w[i],m[i],q,l=withdraw(w[i],m[i],q); return q,l
    def add(i,q,l): w[i]+=q; m[i]+=l
    def frac(k): return -np.expm1(-c[k]*dt)
    for rain,t,rad,pet in zip(P,T,R,PET):
        before=totals(); load=rain[:,None]*conc; solid=np.where(t<0,rain,0); add(0,solid,solid[:,None]*conc)
        liquid=rain-solid; add(1,liquid,liquid[:,None]*conc)
        # Radiation is net available melt energy MJ/m2 per interval, not incoming shortwave.
        melt=np.where(t>=0,np.maximum(t,0)*c['degree_day']*dt/24+rad*c['radiation_eff']/0.334,0)
        q,l=take(0,melt); add(1,q,l)
        q,l=take(1,np.maximum(w[1]-c['canopy_cap'],0)); evap=np.minimum(w[1],pet); w[1]-=evap
        # Solutes remain during evaporation. Routing arrives at surface, not canopy.
        q+=pending/factor; l+=pm/area[:,None]
        infil=np.minimum(q,c['infiltration']*dt*np.where(t<0,c['frozen_fraction'],1)); f=np.divide(infil,q,out=np.zeros(n),where=q>0); add(2,infil,l*f[:,None]); q-=infil; l*=1-f[:,None]
        e=np.minimum(w[2],pet-evap); w[2]-=e; evap+=e
        overflow,ol=take(2,np.maximum(w[2]-c['upper_cap'],0)); q+=overflow; l+=ol
        x,y=take(2,w[2]*frac('percolation')); add(3,x,y)
        x,y=take(3,np.maximum(w[3]-c['lower_cap'],0)); q+=x; l+=y
        x,y=take(3,w[3]*frac('recharge')); add(4,x,y)
        x,y=take(4,np.maximum(w[4]-c['gw_cap'],0)); q+=x; l+=y
        den=np.zeros(n); tf=np.exp2(np.clip((t-20)/10,-20,2)); ox=c['oxygen']
        for i in (2,3,4):
            z=m[i]; wet=w[i]>0
            for src,dst,k,modifier in [(2,1,'mineralization',1),(1,0,'nitrification',ox),(4,3,'dop_decay',1)]:
                x=z[:,src]*(-np.expm1(-c[k]*dt*tf*modifier))*wet; z[:,src]-=x; z[:,dst]+=x
            x=z[:,0]*(-np.expm1(-c['denitrification']*dt*tf*(1-ox)))*wet; z[:,0]-=x; den+=x
        # Reversible P exchange and settling in upper reservoir only.
        z=m[2]; wet=w[2]>0
        x=sed[:,0]*frac('release')*wet; sed[:,0]-=x; z[:,3]+=x
        x=z[:,3]*frac('sorption')*wet; z[:,3]-=x; sed[:,0]+=x
        x=z[:,5]*frac('settling')*wet; z[:,5]-=x; sed[:,1]+=x
        x,y=take(4,w[4]*frac('baseflow')); q+=x; l+=y
        pending,pm,out,export=route44(q*factor,l*area[:,None],dest)
        inp=(load*area[:,None]).sum(axis=0); loss=np.array([out+np.dot(evap,factor),export[:3].sum()+np.dot(den,area),export[3:].sum()]); incoming=np.array([np.dot(rain,factor),inp[:3].sum(),inp[3:].sum()]); after=totals(); err=before+incoming-loss-after
        if not np.isfinite(after).all() or np.any(abs(err)>1e-7+1e-12*(before+incoming)) or (w< -1e-10).any() or (m< -1e-10).any(): raise ArithmeticError('Mass balance or state failure')
        rows.append(dict(discharge_m3_s=out/(dt*3600),SWE_mm=np.average(w[0],weights=area),ET_mm=np.average(evap,weights=area),soil_mm=np.average(w[2]+w[3],weights=area),gw_mm=np.average(w[4],weights=area),TDN_kg=export[:3].sum(),TP_kg=export[3:].sum(),denitrification_kg=np.dot(den,area),water_error_m3=err[0],N_error_kg=err[1],P_error_kg=err[2]))
    return pd.DataFrame(rows)

def run_experimental(project,obs,output):
    meta=inspect_project(project)
    if [x.split()[0] for x in meta['modules']]!=MODULES or meta['macros'] or len(meta['observations'])!=1: raise NotImplementedError('Only explicit v0.80 experimental modules supported; use native runner otherwise')
    lines=read_text(project)[0].splitlines()
    for name in ('Initial_State','Final_State'):
        if name+':' in lines:
            a,b=section(lines,name)
            if any(x.strip() for x in lines[a:b]): raise NotImplementedError('Restart unsupported')
    n=meta['dimensions']['nhru']; raw=parameters(project)
    p={k[3:]:np.asarray(v,float) for k,v in raw.items() if k.startswith('py_')}
    area=np.broadcast_to(np.asarray(raw['hru_area'],float),(n,)); station=np.broadcast_to(p.pop('station'),(n,)); dest=np.broadcast_to(p.pop('destination'),(n,))
    if (station<1).any() or (station!=station.astype(int)).any() or (dest!=dest.astype(int)).any(): raise ValueError('Invalid mapping')
    df,units,dt=observations(obs); start,end=[pd.Timestamp(*map(int,x.split())) for x in meta['dates']]; times=pd.date_range(start+pd.Timedelta(hours=dt),end,freq=pd.Timedelta(hours=dt))
    if not len(times) or times[-1]!=end or not times.isin(df.index).all(): raise ValueError('Incomplete forcing coverage')
    def forcing(k,u):
        cols=[f'{k}({int(i)})' for i in station]
        if any(units.get(x)!=u for x in cols): raise ValueError(f'Required {k} ({u})')
        return df.loc[times,cols].to_numpy()
    out=simulate(area,dest.astype(int)-1,forcing('p','mm/int'),forcing('t','C'),forcing('melt_energy','MJ/m2/int'),forcing('pet','mm/int'),p,dt); out.insert(0,'time',times); out.to_csv(output,index=False); return out
