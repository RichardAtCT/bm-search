import json, time, warnings, os; warnings.filterwarnings('ignore')
import pandas as pd, numpy as np
from astroquery.vizier import Vizier
from astropy.coordinates import SkyCoord
import astropy.units as u
ids = json.load(open('vz_rel.json'))
d = pd.read_csv('/mnt/project-files/bm-search/rnaas-zenodo/candidates.csv')
coords = SkyCoord(d.ra_deg_ep2015p4.values*u.deg, d.dec_deg_ep2015p4.values*u.deg)
v = Vizier(columns=['_r','_q'], row_limit=-1); v.VIZIER_SERVER='vizier.cfa.harvard.edu'; v.TIMEOUT=180
done = set(l.split('\t')[0] for l in open('vz_log.tsv')) if os.path.exists('vz_log.tsv') else set()
with open('vz_log.tsv','a') as f:
    for cat in ids:
        if cat in done: continue
        res=None
        for k in range(3):
            try: res=v.query_region(coords, radius=15*u.arcsec, catalog=[cat]); break
            except Exception as e: time.sleep(10)
        if res is None: f.write(f'{cat}\tERROR\t\n'); f.flush(); continue
        pairs=[]
        for name in res.keys():
            t=res[name]
            for q,r in zip(np.asarray(t['_q']), np.asarray(t['_r'])): pairs.append(f'{int(q)}:{name}:{float(r):.3f}')
        f.write(f'{cat}\tOK\t{";".join(pairs)}\n'); f.flush()
print('done')
