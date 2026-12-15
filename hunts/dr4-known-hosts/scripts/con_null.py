import sys,os,json; sys.path.insert(0,'src')
import epochfit as ef, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
r=pd.read_csv('work/rv_uncovered.csv',dtype={'sid4':'int64'}).set_index('pl_name')
gs=pd.read_csv('raw/dr4/gaia_source.csv').set_index('source_id')
cg=pd.read_csv('work/controls_gaia.csv'); nss=set(pd.read_csv('work/controls_with_nss.csv').source_id)
cg=cg[~cg.source_id.isin(nss)&cg.source_id.apply(lambda s: os.path.exists(f'raw/epoch/{s}.vot'))]
d=pd.read_csv('work/uncovered_constrained.csv').set_index('planet')
rng=np.random.default_rng(11); res=[]
for nm in sys.argv[1:]:
    p=r.loc[nm]; sid=int(p.sid4); G=gs.phot_g_mean_mag[sid]
    e=p.pl_orbeccen if p.pl_orbeccen==p.pl_orbeccen else 0.0; om=p.pl_orblper if p.pl_orblper==p.pl_orblper else 90.0
    pool=cg.iloc[np.argsort(np.abs(cg.phot_g_mean_mag-G).values)[:25]]
    nul=[]
    for cs in pool.source_id:
        try:
            D=ef.load(int(cs)); c=ef.constrained_rv(D,p.pl_orbper,e,p.pl_rvamp,om,gs.parallax[sid],p.st_mass,tp=None,ncos=99,nOm=48,nph=24); nul.append(c['dchi2_best'])
        except Exception as ex: pass
    nul=np.array(nul); real=d.loc[nm,'free_dchi2']
    print(f"{nm:16s} G={G:5.2f} real={real:6.1f} ctrl n={len(nul)} med={np.median(nul):5.1f} 95%={np.percentile(nul,95):5.1f} max={nul.max():5.1f} frac>=real={np.mean(nul>=real):.2f}",flush=True)
    res.append(dict(planet=nm,real=real,n=len(nul),med=np.median(nul),p95=np.percentile(nul,95),mx=nul.max(),frac=np.mean(nul>=real)))
pd.DataFrame(res).to_csv('work/con_null.csv',index=False,mode='a',header=not os.path.exists('work/con_null.csv'))
