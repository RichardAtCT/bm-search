import pandas as pd, numpy as np
p=pd.read_csv('work/planets.csv',dtype={'sid4':'Int64','sid3':'Int64'}); h=pd.read_csv('work/hosts.csv',dtype={'sid':'int64'}).set_index('sid')
gs=pd.read_csv('raw/dr4/gaia_source.csv').set_index('source_id')
p=p.dropna(subset=['sid4']); p['sid4']=p.sid4.astype(int)
p['plx']=p.sid4.map(gs.parallax).fillna(p.sy_plx)
p['msini']=p.pl_msinij.fillna(p.pl_bmassj)
a=(p.st_mass*(p.pl_orbper/365.25)**2)**(1/3)
p['a0_min_mas']=p.msini*9.546e-4/p.st_mass*a*p.plx
p['in_esa']=p.sid4.map(h.in_esa)
rv=p[(p.rv_flag==1)&p.pl_orbper.between(30,20000)]
print('RV planets P 30d-55yr:',len(rv),'hosts',rv.sid4.nunique())
for thr in [0.01,0.02,0.05,0.1]:
    s=rv[rv.a0_min_mas>thr]; print(thr,'planets',len(s),'hosts',s.sid4.nunique(),'hosts in ESA',s[s.in_esa].sid4.nunique())
# which a0>0.05 not in ESA, by period bins
s=rv[(rv.a0_min_mas>0.03)&~rv.in_esa.astype(bool)]
print(pd.cut(s.pl_orbper,[30,100,300,1000,2000,4000,1e5]).value_counts().sort_index())
s.sort_values('a0_min_mas',ascending=False)[['pl_name','pl_orbper','msini','pl_bmassprov','sy_dist','sy_gaiamag','a0_min_mas']].to_csv('work/rv_not_esa.csv',index=False)
print(s.sort_values('a0_min_mas',ascending=False)[['pl_name','pl_orbper','msini','pl_bmassprov','sy_dist','sy_gaiamag','a0_min_mas']].head(40).to_string())
# ESA range
e=rv[rv.in_esa.astype(bool)]; print('ESA P range',e.pl_orbper.describe().to_dict()); print('ESA a0 range', e.a0_min_mas.describe().to_dict())
