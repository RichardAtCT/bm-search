import pandas as pd, numpy as np
R='raw/dr4/'
p=pd.read_csv('work/planets.csv',dtype={'sid4':'Int64','sid3':'Int64'})
gs=pd.read_csv(R+'gaia_source.csv').set_index('source_id')
esa=set(pd.read_csv('raw/rv_constrained_single_systems.csv').source_id)|set(pd.read_csv('raw/rv_constrained_multiple_systems.csv').source_id)|set(pd.read_csv('raw/rv_combined_orbital_solutions.csv').source_id)
gec=pd.read_csv('raw/gaia_exoplanet_candidates.csv')
orb=pd.concat([pd.read_csv(R+'nss_two_body_orbit.csv').assign(tab='main'),pd.read_csv(R+'nss_two_body_orbit_supp.csv').assign(tab='supp')])
acc=pd.concat([pd.read_csv(R+'nss_acceleration_astro.csv').assign(tab='main'),pd.read_csv(R+'nss_acceleration_astro_supp.csv').assign(tab='supp')])
mul=pd.concat([pd.read_csv(R+'nss_multiple_orbits.csv').assign(tab='main'),pd.read_csv(R+'nss_multiple_orbits_supp.csv').assign(tab='supp')])
print('orbit sol types', orb.solution_type.value_counts().to_dict())
hosts=p.dropna(subset=['sid4']).groupby('sid4')
rows=[]
for sid,g in hosts:
    sid=int(sid)
    r=dict(sid=sid,host=g.hostname.iloc[0],npl=len(g),methods=';'.join(sorted(set(g.discoverymethod))),
           dist=g.sy_dist.iloc[0],mstar=g.st_mass.iloc[0],G=gs.phot_g_mean_mag.get(sid,np.nan),ruwe=gs.ruwe.get(sid,np.nan),
           plx=gs.parallax.get(sid,np.nan),in_esa=sid in esa, in_gec=sid in set(gec.source_id),
           known_periods=';'.join(f'{x:.4g}' for x in g.pl_orbper.dropna()),
           maxmass_mj=g.pl_bmassj.max())
    o=orb[orb.source_id==sid]; a=acc[acc.source_id==sid]; m=mul[mul.source_id==sid]
    r['orbit']=';'.join(f"{t}:{s}:P={P:.4g}" for t,s,P in zip(o.tab,o.solution_type,o.period)) if len(o) else ''
    r['accel']=';'.join(f"{t}:{s}:sig={x:.3g}" for t,s,x in zip(a.tab,a.solution_type,a.significance)) if len(a) else ''
    r['multi']=';'.join(f"{t}" for t in m.tab) if len(m) else ''
    rows.append(r)
h=pd.DataFrame(rows)
h['has_nss']=(h.orbit!='')|(h.accel!='')|(h.multi!='')
print('hosts',len(h),'in ESA known-system fits',h.in_esa.sum(),'has NSS',h.has_nss.sum(),'NSS & not ESA',(h.has_nss&~h.in_esa).sum())
print('ruwe>1.4 & no NSS & not ESA',((h.ruwe>1.4)&~h.has_nss&~h.in_esa).sum())
h.to_csv('work/hosts.csv',index=False)
x=h[h.has_nss&~h.in_esa].sort_values('dist')
pd.set_option('display.width',250); pd.set_option('display.max_colwidth',60)
print(x[['host','methods','dist','G','ruwe','known_periods','maxmass_mj','orbit','accel','in_gec']].to_string())
