import sys; sys.path.insert(0,'src')
import epochfit as ef, numpy as np, pandas as pd, os
s=pd.read_csv('raw/rv_constrained_single_systems.csv'); s=s[s.solution_type=='OrbitalAlternativeExtRvConstrained'].drop_duplicates('source_id').set_index('source_id')
ids=[int(x) for x in open('work/ids_bench.txt').read().split()]
rows=[]
for sid in ids:
    if not os.path.exists(f'raw/epoch/{sid}.vot'): continue
    r=s.loc[sid]; D=ef.load(sid)
    pl=[dict(P=r.p_rv,e=r.e_rv,tp=r.t0_rv,K=r.k_rv,omega=np.degrees(r.arg_per_rv)%360)]
    ff=ef.free_ti(D,pl); q=ff['planets'][0]
    rows.append(dict(name=r.source_name,P=r.p_rv,a0_rv=r.a0_rv,esa_a0=r.semi_major_axis,esa_i=np.degrees(r.inclination),esa_om=np.degrees(r.argument_periastron)%360,om_rv=np.degrees(r.arg_per_rv)%360,esa_Om=np.degrees(r.longitude_node)%360,a0=q['a0'],i=q['inc'],i_sd=q['inc_sd'],om=q['om'],Om=q['Om'],dchi2=ff['dchi2']))
d=pd.DataFrame(rows); pd.set_option('display.width',250); print(d.round(2).to_string())
d.to_csv('work/bench_free.csv',index=False)
