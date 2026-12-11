import pandas as pd,numpy as np,glob,requests
df=pd.concat([pd.read_parquet(f) for f in glob.glob('data/raw/decam_instcal_*.parquet')])
df=df[df.archive_filename.str.contains('_ooi_')&(pd.to_datetime(df.release_date)<='2026-12-11')].dropna(subset=['ra_center','dec_center'])
df['band']=df.ifilter.str.split().str[0]
df=df[df.band.isin(['r','i','z','VR','g'])]
df=df.sort_values('archive_filename').drop_duplicates('dateobs_center',keep='last')
df['t']=pd.to_datetime(df.dateobs_center,format='ISO8601')
df['cell']=(np.round(df.ra_center*np.cos(np.radians(df.dec_center))/0.2)).astype(int).astype(str)+'_'+(np.round(df.dec_center/0.2)).astype(int).astype(str)
g=df.groupby(['caldat','cell','band']).agg(n=('md5sum','size'),texp=('exposure','median'),ra=('ra_center','median'),dec=('dec_center','median'),t0=('t','min'),t1=('t','max'),prop=('proposal','first')).reset_index()
g['span']=(g.t1-g.t0).dt.total_seconds()/3600
from astropy.coordinates import SkyCoord;import astropy.units as u
c=SkyCoord(g.ra.values*u.deg,g.dec.values*u.deg);g['elat']=c.barycentrictrueecliptic.lat.deg;g['glat']=c.galactic.b.deg
off={'g':-0.9,'r':0,'i':0.25,'z':0.2,'VR':0.1}
base={'g':23.6,'r':23.4,'i':23.0,'z':22.4,'VR':23.9}
g['depth']=g.band.map(base)+1.25*np.log10(g.texp/90)+1.25*np.log10(g.n.clip(upper=40))+g.band.map(off)
s=g[(g.span>=2.5)&(g.n>=15)&(g.elat.abs()<20)&(g.glat.abs()>15)&(g.depth>=25.3)].copy()
pi=pd.read_csv('data/proposal_pi.csv').set_index('prop').pi.to_dict()
URL="https://astroarchive.noirlab.edu/api/adv_search/find/?rectype=file&limit=1"
for p in set(s.prop)-set(pi):
    q={"outfields":["proposal","PROPOSER"],"search":[["instrument","decam"],["proc_type","instcal"],["proposal",p]]}
    try: r=requests.post(URL,json=q,timeout=60).json(); pi[p]=r[1].get('PROPOSER') if len(r)>1 else None
    except Exception: pi[p]=None
pd.DataFrame(list(pi.items()),columns=['prop','pi']).to_csv('data/proposal_pi.csv',index=False)
s['pi']=s.prop.map(pi)
tno=['Trilling','David Trilling','Pena','Lin','Heinze','French','Parker','Malhotra','Pandey','Lopes','Mamajek','Frieman','Zenteno','Sheppard','Trujillo','Gerdes','Bernardinelli','Napier']
s['tno']=s.pi.isin(tno)
s['gb']=s.n.clip(upper=40)*61*5.2/1000
s=s.sort_values('depth',ascending=False)
s.to_csv('data/target_fieldnights.csv',index=False)
pd.set_option('display.width',250)
print(s[~s.tno][['caldat','cell','band','pi','prop','n','texp','span','ra','dec','elat','glat','depth','gb']].head(70).to_string())
