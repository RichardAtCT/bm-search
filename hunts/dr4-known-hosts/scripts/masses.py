import pandas as pd, numpy as np
from scipy.optimize import brentq
R='raw/dr4/'
x=pd.read_csv('nss_orbits_nonesa.csv')
gs=pd.read_csv(R+'gaia_source.csv').set_index('source_id')
ms=pd.concat([pd.read_csv(R+'nss_masses.csv'),pd.read_csv(R+'nss_masses_supp.csv')]).drop_duplicates('source_id').set_index('source_id')
def m2dark(a0,plx,P,m1):
    if not (a0>0 and plx>0 and P>0 and m1>0): return np.nan
    a1=a0/plx; Py=P/365.25
    f=lambda m2: (m1+m2)**(1/3)*Py**(2/3)*m2/(m1+m2)-a1
    try: return brentq(f,1e-6,50)
    except: return np.nan
x['plx']=x.sid.map(gs.parallax)
x['m1_used']=x.sid.map(ms.m1).fillna(x.m1)
x['m2_dark_MJ']=[m2dark(a,p,P,m)*1047.6 for a,p,P,m in zip(x.a0,x.plx,x.P,x.m1_used)]
x['esa_m2lo_MJ']=x.sid.map(ms.m2_lower)*1047.6; x['esa_m2hi_MJ']=x.sid.map(ms.m2_upper)*1047.6; x['esa_flag']=x.sid.map(ms.flag)
x.to_csv('nss_orbits_nonesa.csv',index=False)
pd.set_option('display.width',250)
y=x[(x.P>50)&x.stype.isin(['Orbital','OrbitalAlternative','AstroSpectroSB1','OrbitalPoorlyConstrained'])].sort_values('sig',ascending=False).drop_duplicates('sid')
print(y[['host','dist','G','stype','P','e','a0','inc','sig','m1_used','m2_dark_MJ','esa_m2lo_MJ','esa_m2hi_MJ','esa_flag','known_P','matches_known','in_gec']].round(3).to_string())
