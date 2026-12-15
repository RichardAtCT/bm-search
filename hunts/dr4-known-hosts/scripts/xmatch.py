import pandas as pd, numpy as np, subprocess, io, os, sys, time, requests
OUT='raw/dr4'; os.makedirs(OUT,exist_ok=True)
d=pd.read_csv('raw/nea/pscomppars.csv')
d['sid4']=d.gaia_dr4_id.str.replace('Gaia DR4 ','').astype('Int64')
d['sid3']=d.gaia_dr3_id.str.replace('Gaia DR3 ','').astype('Int64')
print('dr3==dr4 frac', (d.sid4==d.sid3).mean())
ids=sorted(set(d.sid4.dropna().astype(int)))
print(len(ids))
def tap(q):
    for k in range(4):
        r=requests.post('https://gea.esac.esa.int/tap-server/tap/sync',data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=120)
        if r.ok and not r.text.startswith('<'): return pd.read_csv(io.StringIO(r.text))
        print('retry',r.status_code,r.text[:300]); time.sleep(5)
    raise RuntimeError(q[:200])
tabs={'gaia_source':'source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,bp_rp,ruwe,astrometric_excess_noise,ipd_frac_multi_peak,ipd_gof_harmonic_amplitude,visibility_periods_used,radial_velocity,teff,logg,mh,astrometry_origin',
 'nss_two_body_orbit':'*','nss_two_body_orbit_supp':'*','nss_acceleration_astro':'*','nss_acceleration_astro_supp':'*','nss_masses':'*','nss_masses_supp':'*','nss_multiple_orbits':'*','nss_multiple_orbits_supp':'*'}
for t,cols in tabs.items():
    fn=f'{OUT}/{t}.csv'
    if os.path.exists(fn): continue
    parts=[]
    for i in range(0,len(ids),400):
        q=f"SELECT {cols} FROM gaiadr4.{t} WHERE source_id IN ({','.join(map(str,ids[i:i+400]))})"
        parts.append(tap(q))
    df=pd.concat(parts); df.to_csv(fn,index=False); print(t,len(df))
d.to_csv('work/planets.csv',index=False)
