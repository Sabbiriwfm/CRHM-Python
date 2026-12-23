import numpy as np
from crhm_processes import simulate

def fixture(n):
    p=dict(canopy_cap=1,upper_cap=20,lower_cap=40,gw_cap=100,infiltration=3,frozen_fraction=.1,percolation=.05,recharge=.03,baseflow=.02,degree_day=3,radiation_eff=.5,mineralization=.02,nitrification=.03,denitrification=.01,dop_decay=.02,sorption=.01,release=.005,settling=.01,oxygen=.5)
    p.update({'conc_'+k:.1 for k in ('NO3','NH4','DON','SRP','DOP','PP')}); return p

def test():
    for n in (1,3,45,3147):
        for dt in (1,6,24):
            p=fixture(n); a=np.linspace(.01,1,n); d=np.full(n,n-1); d[-1]=-1
            P=np.zeros((48,n)); P[:8]=2; P[20:25]=10; T=np.full_like(P,5); T[:12]=-5; R=np.full_like(P,.2); E=np.full_like(P,.1)
            r=simulate(a,d,P,T,R,E,p,dt); print(n,dt,r[['water_error_m3','N_error_kg','P_error_kg']].abs().max().to_list(),'PASS')
    try: simulate([1,1],np.array([1,0]),np.zeros((2,2)),np.zeros((2,2)),np.zeros((2,2)),np.zeros((2,2)),fixture(2),1)
    except ValueError: print('Cycle rejection PASS')
    else: raise AssertionError('Cycle accepted')
if __name__=='__main__': test()
