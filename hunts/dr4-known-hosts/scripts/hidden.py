import pandas as pd, numpy as np
pd.set_option('display.width',260); pd.set_option('display.max_colwidth',40); pd.set_option('display.max_rows',300)
R='raw/dr4/'
h=pd.read_csv('hosts.csv',dtype={'sid':'int64'}).set_index('sid')
orb=pd.concat([pd.read_csv(R+'nss_two_body_orbit.csv').assign(tab='main'),pd.read_csv(R+'nss_two_body_orbit_supp.csv').assign(tab='supp')])
ms=pd.concat([pd.read_csv(R+'nss_masses.csv').assign(mtab='main'),pd.read_csv(R+'nss_masses_supp.csv').assign(mtab='supp')])
gs=pd.read_csv(R+'gaia_source.csv').set_index('source_id')
orb=orb[orb.source_id.isin(h.index[~h.in_esa])]
rows=[]
for _,o in orb.iterrows():
    sid=o.source_id; H=h.loc[sid]
    kp=[float(x) for x in str(H.known_periods).split(';') if x not in ('nan','')]
    match=any(abs(o.period/k-1)<0.1 for k in kp)
    m=ms[(ms.solution_id==o.solution_id)]
    m2=m.m2.iloc[0] if len(m) else np.nan; m2l=m.m2_lower.iloc[0] if len(m) else np.nan; m2u=m.m2_upper.iloc[0] if len(m) else np.nan
    m1=m.m1.iloc[0] if len(m) else H.mstar
    rows.append(dict(host=H.host,sid=sid,methods=H.methods,dist=H.dist,G=H.G,tab=o.tab,stype=o.solution_type,P=o.period,Perr=o.period_error,e=o.eccentricity,
        a0=o.semi_major_axis,inc=o.inclination,sig=o.significance,m1=m1,m2_MJ=m2*1047.6 if pd.notna(m2) else np.nan,m2lo=m2l*1047.6,m2hi=m2u*1047.6,known_P=H.known_periods,matches_known=match,in_gec=H.in_gec,flag=m.flag.iloc[0] if len(m) else ''))
x=pd.DataFrame(rows).sort_values(['P'])
x.to_csv('nss_orbits_nonesa.csv',index=False)
print(x[(x.P>50)][['host','methods','dist','G','tab','stype','P','e','a0','inc','sig','m1','m2_MJ','m2lo','m2hi','known_P','matches_known','in_gec']].to_string())
