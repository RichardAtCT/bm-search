import sys,os; sys.path.insert(0,'src')
import epochfit as ef, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
r=pd.read_csv('work/rv_uncovered.csv',dtype={'sid4':'int64'}).set_index('pl_name')
gs=pd.read_csv('raw/dr4/gaia_source.csv').set_index('source_id')
for nm in sys.argv[1:]:
    p=r.loc[nm]; sid=int(p.sid4); D=ef.load(sid)
    e=p.pl_orbeccen if p.pl_orbeccen==p.pl_orbeccen else 0.0; om=p.pl_orblper if p.pl_orblper==p.pl_orblper else 90.0
    tp=p.pl_orbtper if p.pl_orbtper==p.pl_orbtper else None
    def sub(mask): return {k:(v[mask] if isinstance(v,np.ndarray) and len(v)==len(mask) else v) for k,v in D.items()}
    jd=D['jd']; med=np.median(jd)
    # FoV: approximate by sign of scan angle derivative is not available; use even/odd transit index as alternative split
    for lab,m in [('all',np.ones(len(jd),bool)),('early',jd<med),('late',jd>=med),('even',np.arange(len(jd))%2==0),('odd',np.arange(len(jd))%2==1)]:
        c=ef.constrained_rv(sub(m),p.pl_orbper,e,p.pl_rvamp,om,gs.parallax[sid],p.st_mass,tp=tp)
        pc=np.array(c['post_cosi']); ci=np.array(c['cosi'])
        print(f"{nm:14s} {lab:5s} n={c['n']:3d} dchi2={c['dchi2_best']:6.1f} m16/50/84={c['m16']:.2f}/{c['m50']:.2f}/{c['m84']:.2f} best_i={c['best_inc']:.0f} P(|cos i|>0.5)={c['p_abscosi_gt_0p5']:.2f}")
