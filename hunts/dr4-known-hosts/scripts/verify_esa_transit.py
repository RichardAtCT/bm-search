import sys,os; sys.path.insert(0,'src')
import epochfit as ef, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from scipy.optimize import least_squares
R='raw/dr4/'
orb=pd.concat([pd.read_csv(R+'nss_two_body_orbit.csv'),pd.read_csv(R+'nss_two_body_orbit_supp.csv')])
names={'TOI-1260':1053809778428567680,'K2-284':3413793491812093824,'TIC 390586021':6181420703109363712,'TOI-1533':1998672961158273024,'TOI-3693':404433018447476096,'TOI-5614':1682986856243884032,'TOI-1416':1491634422837862400,'WASP-68':6860535606196306304,'TOI-756':6129327525817451648,'TOI-5217':0}
h=pd.read_csv('work/hosts.csv',dtype={'sid':'int64'}).set_index('host')
out=[]
def campbell_cols(D,P,e,tp,om,Om,inc,a0):
    A,B,F,G=ef.campbell_to_ti(a0,om,Om,inc); return ef.orbit_cols(D,P,e,tp)@np.array([A,B,F,G])
for nm in sys.argv[1:] if len(sys.argv)>1 else ['TOI-1260','K2-284','TIC 390586021','TOI-1533','TOI-3693','TOI-5614','TOI-1416','WASP-68','TOI-756','TOI-5217','TOI-929','TOI-677']:
    if nm not in h.index: print('no host',nm); continue
    sid=int(h.loc[nm,'sid']); fn=f'raw/epoch/{sid}.vot'
    if not os.path.exists(fn): print('no epochs',nm,sid); continue
    o=orb[orb.source_id==sid].sort_values('significance',ascending=False)
    o=o[o.solution_type.isin(['Orbital','OrbitalAlternative','OrbitalPoorlyConstrained'])].iloc[0]
    D0=ef.load(sid); D,ncl=ef.clip_transits(D0)
    tp0=2457936.875+o.t_periastron
    f0=ef.jitter_fit(ef.base(D),D['w'],D['sig'])
    def fitset(Dx,P,e,tp):
        M=np.column_stack([ef.base(Dx),ef.orbit_cols(Dx,P,e,tp)]); f=ef.jitter_fit(M,Dx['w'],Dx['sig']); g=ef.jitter_fit(ef.base(Dx),Dx['w'],Dx['sig'])
        return f['ll']-g['ll'], ef.ti_to_campbell(*f['x'][5:9])
    dl,(a0,om,Om,inc)=fitset(D,o.period,o.eccentricity,tp0)
    jd=D['jd']; med=np.median(jd)
    sub=lambda m:{k:(v[m] if isinstance(v,np.ndarray) and len(v)==len(m) else v) for k,v in D.items()}
    dE,cE=fitset(sub(jd<med),o.period,o.eccentricity,tp0); dL,cL=fitset(sub(jd>=med),o.period,o.eccentricity,tp0)
    ev=np.arange(len(jd))%2==0; dV,cV=fitset(sub(ev),o.period,o.eccentricity,tp0); dO,cO=fitset(sub(~ev),o.period,o.eccentricity,tp0)
    b=ef.blind(D0)
    # dark-companion mass
    m1=h.loc[nm,'mstar']; plx=f0['x'][4]
    from scipy.optimize import brentq
    a1=a0/plx; Py=o.period/365.25
    m2=brentq(lambda m:(m1+m)**(1/3)*Py**(2/3)*m/(m1+m)-a1,1e-7,5)*1047.6
    r=dict(host=nm,sid=sid,n=len(jd),esa_type=o.solution_type,esa_P=o.period,esa_e=o.eccentricity,esa_a0=o.semi_major_axis,esa_i=o.inclination,esa_sig=o.significance,
           our_dlnL=dl,our_a0=a0,our_i=inc,early_dlnL=dE,late_dlnL=dL,early_a0=cE[0],late_a0=cL[0],even_dlnL=dV,odd_dlnL=dO,
           blind_bestP=b['P'],blind_dlnL=b['dlnL_orb'],m2_MJ=m2)
    out.append(r); print({k:(round(v,3) if isinstance(v,float) else v) for k,v in r.items()},flush=True)
pd.DataFrame(out).to_csv('work/verify_esa_transit.csv',index=False)
