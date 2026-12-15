import sys,os; sys.path.insert(0,'src')
import epochfit as ef, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
d=pd.read_csv('work/uncovered_constrained.csv')
r=pd.read_csv('work/rv_uncovered.csv',dtype={'sid4':'int64'}).set_index('pl_name')
gs=pd.read_csv('raw/dr4/gaia_source.csv').set_index('source_id')
names=sys.argv[1:] or ['BD+37 3172 b','HD 35759 b','TOI-4465 b','HIP 10090 b','HD 178911 B b','TIC 52059926 b','HD 5388 b','TOI-756 c','eps Ind A b','HD 112987 b']
rng=np.random.default_rng(7)
for nm in names:
    p=r.loc[nm]; sid=int(p.sid4); D=ef.load(sid)
    e=p.pl_orbeccen if p.pl_orbeccen==p.pl_orbeccen else 0.0; om=p.pl_orblper if p.pl_orblper==p.pl_orblper else 90.0
    real=d[d.planet==nm].iloc[0]
    nulls=[]
    for k in range(40):
        Pf=p.pl_orbper*np.exp(rng.uniform(np.log(0.4),np.log(2.5)))
        if abs(Pf/p.pl_orbper-1)<0.15: continue
        c=ef.constrained_rv(D,Pf,e,p.pl_rvamp*(Pf/p.pl_orbper)**(1/3),om,gs.parallax[sid],p.st_mass,tp=None,ncos=99,nOm=48,nph=24)
        nulls.append(c['dchi2_best'])
    nulls=np.array(nulls)
    print(f"{nm:16s} real dchi2(free)={real.free_dchi2:6.1f}  null median={np.median(nulls):5.1f} 90%={np.percentile(nulls,90):5.1f} max={nulls.max():5.1f}  frac>=real={np.mean(nulls>=real.free_dchi2):.2f}",flush=True)
