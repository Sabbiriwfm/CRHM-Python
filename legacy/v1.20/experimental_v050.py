"""Experimental extension, not a native CRHM port. Units: mm, kg/km2 in HRUs; m3, kg in routing; hours."""
import numpy as np
import pandas as pd
from pathlib import Path

SPECIES=('NO3','NH4','DON','SRP','DOP','PP')
def positive(x):
    a=np.asarray(x,float)
    if np.any(~np.isfinite(a)|(a<0)): raise ValueError('Invalid nonnegative input')
    return a

def withdraw(w,m,q):
    q=np.minimum(positive(q),w)
    f=np.divide(q,w,out=np.zeros_like(w),where=w>0)
    moved=m*f[...,None]
    return w-q,m-moved,q,moved

# v0.40: parameterized, conservative soil reservoir (experimental)
def soil40(w,m,water,load,capacity,drain_rate,dt=1):
    w=positive(w)+positive(water); m=positive(m)+positive(load)
    w,m,q,l=withdraw(w,m,np.maximum(w-positive(capacity),0))
    w,m,d,b=withdraw(w,m,w*(-np.expm1(-positive(drain_rate)*dt)))
    return w,m,q+d,l+b

# v0.41: degree-day snow; frozen infiltration not implemented
def snow41(s,m,p,t,conc,degree_day=3,dt=1):
    snow=np.where(t<0,p,0); rain=p-snow
    s=s+snow; m=m+snow[:,None]*conc
    s,m,melt,load=withdraw(s,m,np.maximum(t,0)*degree_day*dt/24)
    return s,m,rain+melt,load+rain[:,None]*conc

# v0.42: first-order N transformations and explicit gaseous sink
def nitrogen42(m,t,oxygen,dt=1):
    m=m.copy(); tf=np.clip(2**((np.asarray(t)-20)/10),0,4)
    a=m[:,2]*(-np.expm1(-.02*tf*dt/24)); m[:,2]-=a; m[:,1]+=a
    a=m[:,1]*(-np.expm1(-.05*tf*oxygen/(1+oxygen)*dt/24)); m[:,1]-=a; m[:,0]+=a
    den=m[:,0]*(-np.expm1(-.03*tf/(1+oxygen)*dt/24)); m[:,0]-=den
    return m,den

# v0.43: P mineralization, reversible sediment exchange, settling
def phosphorus43(m,sed,t,oxygen,dt=1):
    m=m.copy(); sed=sed.copy(); tf=np.clip(2**((np.asarray(t)-20)/10),0,4)
    a=m[:,4]*(-np.expm1(-.02*tf*dt/24)); m[:,4]-=a; m[:,3]+=a
    a=sed[:,0]*(-np.expm1(-.03*tf/(1+oxygen)*dt/24)); sed[:,0]-=a; m[:,3]+=a
    a=m[:,3]*(-np.expm1(-.01*tf*dt/24)); m[:,3]-=a; sed[:,0]+=a
    a=m[:,5]*(-np.expm1(-.1*dt/24)); m[:,5]-=a; sed[:,1]+=a
    return m,sed

# v0.44: explicit one-interval network transfer; -1 means outlet
# Not Muskingum; use existing v0.20 for selected Muskingum tests.
def route44(q,l,dest):
    dest=np.asarray(dest); n=len(q)
    if dest.shape!=(n,) or not np.issubdtype(dest.dtype,np.integer) or np.any((dest< -1)|(dest>=n)|(dest==np.arange(n))): raise ValueError('Invalid destination')
    w=np.zeros(n); m=np.zeros((n,6)); mask=dest>=0
    np.add.at(w,dest[mask],q[mask]); np.add.at(m,dest[mask],l[mask]); return w,m,q[~mask].sum(),l[~mask].sum(axis=0)

# v0.46: illustrative power-law pond hypsometry V=Vmax*(h/hmax)^b
# A=dV/dh. Survey-derived geometry must replace these assumptions.
def geometry46(v,vmax,hmax,b=2):
    if min(vmax,hmax)<=0 or b<1: raise ValueError('Invalid geometry')
    h=hmax*(positive(v)/vmax)**(1/b); a=b*vmax/hmax*(h/hmax)**(b-1)
    return h,a

# v0.45/46 integrated experimental simulation, one pond, explicit routing.
def simulate45(area,dest,precip,temp,pond,enhanced=False,drain=.002):
    area=positive(area); n=len(area); dest=np.asarray(dest); precip=positive(precip); temp=np.asarray(temp,float)
    if np.any(area<=0) or precip.shape!=temp.shape or precip.ndim!=2 or precip.shape[1]!=n or not np.isfinite(temp).all() or not 0<=pond<n: raise ValueError('Invalid forcing or HRUs')
    w=np.zeros(n); m=np.zeros((n,6)); s=w.copy(); sm=m.copy(); pending=w.copy(); pm=m.copy(); sed=np.zeros((n,2)); rows=[]
    # Internally soil/snow depths mm and areal mass kg/km2; convert to m3/kg at routing.
    conc=np.full(6,.1); cap=np.full(n,40.); cap[pond]=1000.; factor=area*1000
    for j,(p,t) in enumerate(zip(precip,temp)):
        W0=np.sum((w+s)*factor)+pending.sum(); M0=((m+sm)*area[:,None]).sum(axis=0)+pm.sum(axis=0)
        N0=M0[:3].sum(); P0=M0[3:].sum()+(sed*area[:,None]).sum()
        s,sm,r,l=snow41(s,sm,p,t,conc)
        w,m,q,load=soil40(w,m,r+pending/factor,l+pm/area[:,None],cap,drain)
        den=np.zeros(n)
        if enhanced:
            oxygen=np.ones(n); m,den=nitrogen42(m,t,oxygen); m,sed=phosphorus43(m,sed,t,oxygen)
        pending,pm,out,export=route44(q*factor,load*area[:,None],dest)
        W1=np.sum((w+s)*factor)+pending.sum(); M1=((m+sm)*area[:,None]).sum(axis=0)+pm.sum(axis=0)
        err=[W0+np.sum(p*factor)-out-W1,N0+np.sum(p*area)*conc[:3].sum()-export[:3].sum()-np.sum(den*area)-M1[:3].sum(),P0+np.sum(p*area)*conc[3:].sum()-export[3:].sum()-M1[3:].sum()-(sed*area[:,None]).sum()]
        np.testing.assert_allclose(err,0,atol=1e-6,rtol=0)
        h,a=geometry46(w[pond]*factor[pond],cap[pond]*factor[pond],2.6096)
        rows.append(dict(step=j+1,discharge_m3_s=out/3600,SWE_mm=np.average(s,weights=area),pond_mm=w[pond],pond_stage_m=float(h),pond_area_m2=float(a),TDN_kg=export[:3].sum(),TP_kg=export[3:].sum(),water_error_m3=err[0],N_error_kg=err[1],P_error_kg=err[2]))
    return pd.DataFrame(rows)

# v0.47: paired-series evaluation; no calibration implemented.
def evaluate47(observed,simulated):
    a=np.asarray(observed,float); b=np.asarray(simulated,float)
    if a.shape!=b.shape or not a.size or not np.isfinite(a).all() or not np.isfinite(b).all(): raise ValueError('Invalid paired series')
    e=b-a; d=np.sum((a-a.mean())**2)
    return dict(RMSE=float(np.sqrt(np.mean(e**2))),bias=float(e.mean()),NSE=float(1-np.sum(e**2)/d) if d else np.nan)

# v0.48: synthetic size test only; real topology must be supplied.
def fixture48(n,steps=96):
    area=np.full(n,1.); dest=np.full(n,n-1,dtype=int); dest[-1]=-1
    p=np.zeros((steps,n)); p[:24]=2; p[48:60]=3; t=np.full_like(p,5); t[:24]=-5
    return area,dest,p,t,n-1

# v0.49: independent external comparison requires explicit unit mapping.
def compare49(native,python,mapping):
    a=native.set_index('timestamp'); b=python.set_index('timestamp')
    if a.index.has_duplicates or b.index.has_duplicates or not a.index.equals(b.index) or not mapping: raise ValueError('Timestamp or mapping mismatch')
    rows=[]
    for x,y in mapping.items():
        metrics=evaluate47(a[x],b[y]); rows.append(dict(native=x,python=y,**metrics,status='MATCH' if np.allclose(a[x],b[y],rtol=1e-8,atol=1e-10) else 'DIFFERENCE'))
    return pd.DataFrame(rows)

# v0.50: integrated regression suite, no native equivalence claim.
def run50(out='CRHM_v050_results'):
    out=Path(out); out.mkdir(exist_ok=True); report=[]
    for n in (1,3,45,3147):
        for enhanced in (False,True):
            d=simulate45(*fixture48(n),enhanced=enhanced)
            d.to_csv(out/f'synthetic_{n}_{enhanced}.csv',index=False)
            report.append(dict(HRUs=n,enhanced=enhanced,steps=len(d),max_water_error=d.water_error_m3.abs().max(),max_N_error=d.N_error_kg.abs().max(),max_P_error=d.P_error_kg.abs().max(),status='PASS'))
    r=pd.DataFrame(report); r.to_csv(out/'regression.csv',index=False); print(r.to_string(index=False)); print('Native equivalence: PENDING; real wetland and Ox Creek execution: PENDING'); return r
if __name__=='__main__': run50()
