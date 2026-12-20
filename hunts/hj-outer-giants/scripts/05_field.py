"""Field-star pool around each HJ/SP host: same cone (same scanning law), |dG|<0.4, |dBP-RP|<0.1, one sync query per host
(Gaia archive aborts jobs at 60 s, so no big upload joins). Cached per host in raw/field/<sid>.parquet with query text + time.
NSS membership and the NSS parallax (DR4 nulls gaia_source.parallax for accelerating stars) are added in 06_field_nss.py."""
import os, json, datetime as dt, time, pandas as pd, numpy as np, pyvo
from concurrent.futures import ThreadPoolExecutor
import sys; sys.path.insert(0, os.path.join(os.path.dirname(__file__), '../../../src'))
from common import tidy_tap_frame, check_row_cap
R = float(os.environ.get('R', 1.0)); D = f'../raw/field_R{R}'; os.makedirs(D, exist_ok=True)
h = pd.read_parquet('../work/hosts.parquet'); h = h[h.cls.isin(['HJ','SP']) & h.phot_g_mean_mag.notna() & h.bp_rp.notna()]
COLS = 'source_id, ra, dec, ecl_lat, phot_g_mean_mag, bp_rp, parallax, parallax_error, ruwe, astrometric_params, visibility_periods_used, ipd_frac_multi_peak, random_index, distance_gspphot, blended'
svc = pyvo.dal.TAPService('https://gea.esac.esa.int/tap-server/tap')
def one(r):
    fn = f'{D}/{r.sid}.parquet'
    a = (f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({r.ra:.6f},{r.dec:.6f},{R})) "
         f"AND phot_g_mean_mag BETWEEN {r.phot_g_mean_mag-0.4:.3f} AND {r.phot_g_mean_mag+0.4:.3f} AND bp_rp BETWEEN {r.bp_rp-0.1:.3f} AND {r.bp_rp+0.1:.3f}")
    if os.path.exists(fn): return 'cached'
    for k in range(4):
        try:
            df = tidy_tap_frame(svc.run_sync(a, maxrec=100000).to_table().to_pandas()); check_row_cap(df, 100000, a); break
        except Exception as e:
            err = str(e)[:150]; time.sleep(5 + 10*k)
    else: return 'fail ' + err
    df['host_sid'] = r.sid; df.to_parquet(fn, index=False)
    json.dump(dict(query=a, timestamp_utc=dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds'), rows=len(df)), open(fn.replace('.parquet','.json'), 'w'))
    return len(df)
rows = list(h.itertuples())[:int(os.environ.get('NMAX', len(h)))]
t0 = time.time()
with ThreadPoolExecutor(int(os.environ.get('NT', 6))) as ex:
    for i, res in enumerate(ex.map(one, rows)):
        if i % 100 == 0 or str(res).startswith('fail'): print(i, res, round(time.time()-t0), flush=True)
