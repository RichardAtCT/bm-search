"""Run digital tracking over all CCDs and nights of one DECam field.
usage: run_field.py FIELD RA DEC BAND NIGHT1,NIGHT2,... [--workers 3]
Exposure index comes from data/raw/decam_instcal_*.parquet (cached archive queries)."""
import sys, os, glob, json, shutil, time, argparse, traceback
import numpy as np, pandas as pd
import concurrent.futures as cf
sys.path.insert(0, os.path.dirname(__file__))
import dl

ap = argparse.ArgumentParser()
ap.add_argument('field'); ap.add_argument('ra', type=float); ap.add_argument('dec', type=float)
ap.add_argument('band'); ap.add_argument('nights')
ap.add_argument('--workers', type=int, default=3); ap.add_argument('--ccds', default='1-61')
ap.add_argument('--dmin', type=float, default=50.)
ap.add_argument('--maxexp', type=int, default=40)
a = ap.parse_args()
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
idx = pd.concat([pd.read_parquet(f) for f in glob.glob(f'{ROOT}/data/raw/decam_instcal_*.parquet')])
idx = idx[idx.archive_filename.str.contains('_ooi_')]
idx['band'] = idx.ifilter.str.split().str[0]
sep = np.hypot((idx.ra_center - a.ra)*np.cos(np.radians(a.dec)), idx.dec_center - a.dec)
idx = idx[(sep < 0.1) & (idx.band == a.band) & idx.caldat.isin(a.nights.split(','))]
idx = idx[pd.to_datetime(idx.release_date) <= pd.Timestamp.now()]
idx = idx.sort_values('archive_filename').drop_duplicates('dateobs_center', keep='last')
def thin(g):
    g = g.sort_values('dateobs_center')
    if len(g) <= a.maxexp: return g
    return g.iloc[np.round(np.linspace(0, len(g)-1, a.maxexp)).astype(int)]
idx = pd.concat([thin(g) for _, g in idx.groupby('caldat')]) if len(idx) else idx
lo, hi = map(int, a.ccds.split('-'))
outdir = f'{ROOT}/out/{a.field}'; os.makedirs(outdir, exist_ok=True)
idx.to_csv(f'{outdir}/exposures.csv', index=False)
print(idx.groupby('caldat').size().to_dict(), flush=True)
if lo == 0: sys.exit(0)

def compute(files, prefix, dmin):
    import track
    track.DMIN = dmin
    try:
        c, f, s = track.run(files, prefix)
        return prefix, len(c), s['limS']
    except Exception as e:
        open(prefix + '_ERROR.txt', 'w').write(traceback.format_exc()); return prefix, -1, str(e)[:100]
    finally:
        shutil.rmtree(os.path.dirname(files[0]), ignore_errors=True)

jobs = [(n, c) for c in range(lo, hi+1) for n in a.nights.split(',')]
with cf.ProcessPoolExecutor(a.workers) as pool:
    futs = []
    for n, c in jobs:
        prefix = f'{outdir}/{n}_c{c:02d}'
        if os.path.exists(prefix + '_stats.json'): continue
        md5 = idx[idx.caldat == n].md5sum.tolist()
        if len(md5) < 6: continue
        sd = f'{ROOT}/scratch/{a.field}_{n}_c{c:02d}'
        # throttle: keep at most workers+1 downloaded jobs waiting
        while sum(not f.done() for f in futs) > a.workers + 1: time.sleep(2)
        files = [p for p in dl.get_many(md5, c, sd, threads=24) if p]
        if len(files) < 6: shutil.rmtree(sd, ignore_errors=True); continue
        futs.append(pool.submit(compute, files, prefix, a.dmin))
        for f in [f for f in futs if f.done()]:
            print(time.strftime('%H:%M:%S'), *f.result(), flush=True); futs.remove(f)
    for f in cf.as_completed(futs): print(time.strftime('%H:%M:%S'), *f.result(), flush=True)
print('DONE', flush=True)
