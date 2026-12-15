import sys,os; sys.path.insert(0,'src')
import epochfit as ef, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
s=pd.read_csv('raw/rv_constrained_single_systems.csv'); s=s[s.solution_type=='OrbitalAlternativeExtRvConstrained'].drop_duplicates('source_id').set_index('source_id')
ids=[int(x) for x in open('work/ids_bench.txt').read().split()]
gs=pd.read_csv('raw/dr4/gaia_source.csv').set_index('source_id')
rows=[]
for sid in ids:
    if not os.path.exists(f'raw/epoch/{sid}.vot'): continue
    r=s.loc[sid]; D=ef.load(sid)
    for mode in ['tp','free']:
        c=ef.constrained_rv(D,r.p_rv,r.e_rv,r.k_rv,np.degrees(r.arg_per_rv),r.parallax,r.m_star_rv if r.m_star_rv>0 else r.m1,tp=(r.t0_rv if mode=='tp' else None))
        esa_m=r.m2_lower*1047.6
        rows.append(dict(name=r.source_name,mode=mode,P=r.p_rv,msini=c['msini_MJ'],m16=c['m16'],m50=c['m50'],m84=c['m84'],esa_m2=esa_m,esa_i=np.degrees(r.inclination),best_i=c['best_inc'],dchi2=c['dchi2_best']))
d=pd.DataFrame(rows); pd.set_option('display.width',200); print(d.round(2).to_string()); d.to_csv('work/bench_con.csv',index=False)
