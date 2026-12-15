import sys,os; sys.path.insert(0,'src')
import epochfit as ef, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
v=pd.read_csv('work/verify_esa_transit.csv')
cg=pd.read_csv('work/controls_gaia.csv'); nss=set(pd.read_csv('work/controls_with_nss.csv').source_id)
cg=cg[~cg.source_id.isin(nss)&cg.source_id.apply(lambda s: os.path.exists(f'raw/epoch/{s}.vot'))]
orb=pd.concat([pd.read_csv('raw/dr4/nss_two_body_orbit.csv'),pd.read_csv('raw/dr4/nss_two_body_orbit_supp.csv')])
Ds={}
for s in cg.source_id[:80]:
    try: D,_=ef.clip_transits(ef.load(int(s))); Ds[s]=D
    except Exception: pass
for _,r in v.iterrows():
    o=orb[(orb.source_id==r.sid)&(orb.solution_type==r.esa_type)].iloc[0]; tp=2457936.875+o.t_periastron
    nul=[]
    for s,D in Ds.items():
        M=np.column_stack([ef.base(D),ef.orbit_cols(D,o.period,o.eccentricity,tp)])
        nul.append(ef.jitter_fit(M,D['w'],D['sig'])['ll']-ef.jitter_fit(ef.base(D),D['w'],D['sig'])['ll'])
    nul=np.array(nul)
    print(f"{r.host:14s} real dlnL={r.our_dlnL:6.1f}  controls n={len(nul)} 95%={np.percentile(nul,95):5.1f} max={nul.max():5.1f} frac>=real={np.mean(nul>=r.our_dlnL):.3f}")
