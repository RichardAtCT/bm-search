import pandas as pd, numpy as np
from scipy import stats
R='raw/dr4/'
p=pd.read_csv('planets.csv',dtype={'sid4':'Int64'})
orb=pd.concat([pd.read_csv(R+'nss_two_body_orbit.csv').assign(tab='main'),pd.read_csv(R+'nss_two_body_orbit_supp.csv').assign(tab='supp')])
orb=orb[orb.solution_type.isin(['Orbital','OrbitalAlternative','OrbitalPoorlyConstrained','AstroSpectroSB1'])]
# one solution per source: prefer Orbital main > OrbitalAlternative main > supp
rank={'Orbital':0,'AstroSpectroSB1':1,'OrbitalAlternative':2,'OrbitalPoorlyConstrained':3}
orb['r']=orb.solution_type.map(rank)+(orb.tab=='supp')*10
orb=orb.sort_values('r').drop_duplicates('source_id')
tr=p[p.tran_flag==1].dropna(subset=['sid4']); trh=set(tr.sid4.astype('int64'))
minP=p.groupby('sid4').pl_orbper.min()
orb['host_transit']=orb.source_id.isin(trh)
orb=orb[orb.period>100]
# exclude orbits matching a known transiting planet (none expected at P>100) 
T=orb[orb.host_transit].copy()
T['host']=T.source_id.map(p.dropna(subset=['sid4']).assign(s=lambda d:d.sid4.astype('int64')).groupby('s').hostname.first())
T['abscosi']=np.abs(np.cos(np.radians(T.inclination)))
print(T[['host','tab','solution_type','period','eccentricity','inclination','inclination_error','significance','abscosi']].sort_values('abscosi').round(3).to_string())
# control: GEC orbits not around known hosts
c=pd.read_csv(R+'gec_orbits.csv')
allhosts=set(p.sid4.dropna().astype('int64'))
c=c[~c.source_id.isin(allhosts)&c.solution_type.isin(['Orbital','OrbitalAlternative','OrbitalPoorlyConstrained'])&(c.period>100)]
c['r']=c.solution_type.map(rank)+(c.tab.str.contains('supp'))*10
c=c.sort_values('r').drop_duplicates('source_id')
c['abscosi']=np.abs(np.cos(np.radians(c.inclination)))
print('control N',len(c),'frac |cos i|<0.04:',(c.abscosi<0.04).mean().round(4),'<0.1:',(c.abscosi<0.1).mean().round(4))
# matched control: significance and period ranges like T
cm=c[c.significance.between(T.significance.min(),max(T.significance.max(),20))&c.period.between(300,3000)]
f04=(cm.abscosi<0.04).mean(); print('matched control N',len(cm),'frac<0.04',round(f04,4),'frac<0.1',round((cm.abscosi<0.1).mean(),4))
n=len(T); k=(T.abscosi<0.04).sum(); print('transit hosts N',n,'k<0.04',k,'binom p (control rate)',stats.binom.sf(k-1,n,f04),'binom p (isotropic 0.04)',stats.binom.sf(k-1,n,0.04))
print('KS vs control',stats.ks_2samp(T.abscosi,cm.abscosi))
T.to_csv('transit_host_orbits.csv',index=False)
