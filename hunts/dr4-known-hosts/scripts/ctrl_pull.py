import pandas as pd, requests, io, time
g=pd.read_csv('raw/gaia_exoplanet_candidates.csv')
ids=sorted(set(g.source_id))
def tap(q):
    for k in range(4):
        r=requests.post('https://gea.esac.esa.int/tap-server/tap/sync',data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=120)
        if r.ok and not r.text.startswith('<'): return pd.read_csv(io.StringIO(r.text))
        print('retry',r.text[:200]); time.sleep(5)
cols='solution_id,source_id,solution_type,significance,period,period_error,eccentricity,inclination,inclination_error,semi_major_axis,semi_major_axis_error,parallax,a_thiele_innes,b_thiele_innes,f_thiele_innes,g_thiele_innes,astrometric_n_good_obs_al,flags'
out=[]
for t in ['nss_two_body_orbit','nss_two_body_orbit_supp']:
    for i in range(0,len(ids),500):
        d=tap(f"SELECT {cols} FROM gaiadr4.{t} WHERE source_id IN ({','.join(map(str,ids[i:i+500]))})"); d['tab']=t; out.append(d)
d=pd.concat(out); d.to_csv('raw/dr4/gec_orbits.csv',index=False); print(len(d), d.source_id.nunique())
