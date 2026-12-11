"""Novelty check for the RNAAS candidate list: SIMBAD (CfA TAP), MOCAdb, UltracoolSheet 2.1.0 (Main + In Progress), BYW Schneider+2026 Table 1."""
import json, re, sys, time, urllib.parse, urllib.request
import numpy as np, pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from astropy.io import ascii

v4 = pd.read_csv('/mnt/project-files/bm-search/v4-survey/candidates.csv')
v4['sample'] = 'v4 survey (s01-s80)'
v5 = pd.read_csv('/mnt/project-files/bm-search/v5-heldout/leads_v5vet.csv')
v5 = v5[v5.verdict == 'L/T candidate'].copy()
v5['sample'] = 'v5 held-out (h01-h12)'
v5['verdict'] = np.where(v5.strong, 'strong candidate', 'candidate')
v5['dist_pc'] = np.where(v5.strong, 1000 / v5.gaia_plx_mas, np.nan)
v5['novelty'] = ''
cols = ['sample','field','source_name','verdict','ra_deg','dec_deg','w2mpro','w1w2','pm_arcsec_yr','j_minus_w2','j_minus_k','ps_i_minus_z','gaia_g','gaia_plx_mas','gaia_plx_err_mas','dist_pc','novelty']
df = pd.concat([v4[cols], v5[cols]], ignore_index=True).rename(columns={'novelty':'vizier13_label_2026_12_10'})
c = SkyCoord(df.ra_deg.values*u.deg, df.dec_deg.values*u.deg)

def sep_match(ra, dec, name, label, rad=5.0):
    ref = SkyCoord(np.asarray(ra, float)*u.deg, np.asarray(dec, float)*u.deg)
    ok = np.isfinite(ref.ra.deg)
    idx, d2, _ = c.match_to_catalog_sky(ref[ok])
    names = np.asarray(name)[ok]
    hit = d2.arcsec < rad
    df[label] = np.where(hit, [f"{names[i]} ({s:.1f}\")" for i, s in zip(idx, d2.arcsec)], '')

ucs = pd.concat([pd.read_csv(f'/tmp/rn/ext/{f}', low_memory=False) for f in ['ucs_main.csv','ucs_inprog.csv']])
# UCS J2000 positions; candidates at 2015.4 with pm <= 0.6"/yr -> <= 9" offset; use 10"
sep_match(pd.to_numeric(ucs.ra_j2000_formula, errors='coerce'), pd.to_numeric(ucs.dec_j2000_formula, errors='coerce'), ucs.name, 'ucs_match', 10)
t = ascii.read('/tmp/rn/ext/byw/Table1.mrt', format='cds').to_pandas()
nm = t['Name-CWISE'].astype(str)
def parse(n):
    m = re.search(r'J(\d\d)(\d\d)(\d\d\.\d+)([+-])(\d\d)(\d\d)(\d\d\.\d+)', n)
    h, mi, s, sg, d, dm, ds = m.groups()
    return 15*(int(h)+int(mi)/60+float(s)/3600), (1 if sg=='+' else -1)*(int(d)+int(dm)/60+float(ds)/3600)
pos = np.array([parse(n) for n in nm])
sep_match(pos[:,0], pos[:,1], 'CWISE '+nm, 'byw_match', 3)  # same CatWISE epoch

def simbad(ra, dec, r=10):
    q = f"SELECT main_id, otype, sp_type, DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{ra},{dec}))*3600 AS sep FROM basic LEFT JOIN mesSpT ON mesSpT.oidref=basic.oid WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{r/3600}))=1 ORDER BY sep"
    q = f"SELECT main_id, otype, sp_type, DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{ra},{dec}))*3600 AS sep FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{r/3600}))=1 ORDER BY sep"
    url = 'https://simbad.cfa.harvard.edu/simbad/sim-tap/sync?' + urllib.parse.urlencode(dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q))
    for k in range(4):
        try:
            txt = urllib.request.urlopen(url, timeout=60).read().decode()
            rows = txt.strip().splitlines()[1:]
            return '; '.join(r.replace('"','') for r in rows)
        except Exception as e:
            err = str(e); time.sleep(5*(k+1))
    return 'ERROR ' + err

def moca(ra, dec, r=10):
    data = urllib.parse.urlencode({'search-type':'star','search-query':f'coord({ra},{dec},{r})'}).encode()
    for k in range(4):
        try:
            d = json.loads(urllib.request.urlopen(urllib.request.Request('https://mocadb.ca/api/search', data=data), timeout=120).read())
            row = {x.get('label','').strip(): re.sub('<[^>]+>','',str(x.get('value',''))).strip() for x in d[0]['data']}
            if 'No object was found' in row: return ''
            return f"{row.get('Designation:','?')} | SpT {row.get('Spectral Type:','')} | origin {row.get('Object Origin:','')} | ({row.get('R.A. (deg) :','')},{row.get('Decl. (deg) :','')})"
        except Exception as e:
            err = str(e); time.sleep(5*(k+1))
    return 'ERROR ' + err

sb, mc = [], []
for i, r in df.iterrows():
    sb.append(simbad(r.ra_deg, r.dec_deg)); mc.append(moca(r.ra_deg, r.dec_deg))
    print(i, r.source_name, '|', sb[-1][:80], '|', mc[-1][:100], flush=True)
df['simbad_10arcsec'] = sb; df['mocadb_10arcsec'] = mc
df.to_csv('/tmp/rn/novelty_all.csv', index=False)
