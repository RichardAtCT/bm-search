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

off = pd.read_csv(f'{ROOT}/data/decam_ccd_offsets.csv')
off['ext'] = off['hdu:hdu_idx'].astype(int) + 1
OFF = off.set_index('ext')[['dx', 'dy']]
HX, HY = 0.2992/2, 0.1496/2  # CCD half-sizes on the sky (deg): long axis along RA

def needed(g, c):
    """(md5, ext) pairs whose CCD overlaps target CCD c of the mid-night exposure (dithers)."""
    g = g.sort_values('dateobs_center').reset_index(drop=True)
    r = g.iloc[len(g)//2]; cd = np.cos(np.radians(r.dec_center))
    tx, ty = r.ra_center*cd + OFF.dx[c], r.dec_center + OFF.dy[c]
    out = []
    for _, e in g.iterrows():
        ex, ey = e.ra_center*cd + OFF.dx.values, e.dec_center + OFF.dy.values
        ok = (abs(ex - tx) < 2*HX + 0.003) & (abs(ey - ty) < 2*HY + 0.003)
        exts = set(OFF.index[ok]) | {c}
        out += [(e.md5sum, j) for j in sorted(exts)]
    return out

def compute(files, prefix, dmin, target):
    import track
    track.DMIN = dmin
    try:
        c, f, s = track.run(files, prefix, target=target)
        return prefix, len(c), s['limS']
    except Exception as e:
        open(prefix + '_ERROR.txt', 'w').write(traceback.format_exc()); return prefix, -1, str(e)[:100]

nights = a.nights.split(',')
jobs = [(n, c) for n in nights for c in range(lo, hi+1)]
pend = {n: 0 for n in nights}
def cleanup(futs):
    for f in [f for f in futs if f.done()]:
        print(time.strftime('%H:%M:%S'), *f.result(), flush=True); futs.remove(f)
    for n in nights:
        if submitted_all.get(n) and not any(f.night == n for f in futs):
            shutil.rmtree(f'{ROOT}/scratch/{a.field}_{n}', ignore_errors=True)
submitted_all = {}
with cf.ProcessPoolExecutor(a.workers) as pool:
    futs = []
    for i, (n, c) in enumerate(jobs):
        prefix = f'{outdir}/{n}_c{c:02d}'
        last = (i == len(jobs)-1) or jobs[i+1][0] != n
        g = idx[idx.caldat == n]
        if not os.path.exists(prefix + '_stats.json') and len(g) >= 6:
            sd = f'{ROOT}/scratch/{a.field}_{n}'; os.makedirs(sd, exist_ok=True)
            while sum(not f.done() for f in futs) > a.workers + 1: time.sleep(2)
            need = needed(g, c)
            import concurrent.futures as cf2
            with cf2.ThreadPoolExecutor(24) as ex:
                res = list(ex.map(lambda mj: dl.get(mj[0], mj[1], f"{sd}/{mj[0]}_{mj[1]:02d}.fits.fz"), need))
            files = [p for p in res if p]
            if sum(p.endswith(f'_{c:02d}.fits.fz') for p in files) >= 3 and len(set(os.path.basename(p)[:32] for p in files)) >= 6:
                fu = pool.submit(compute, files, prefix, a.dmin, c); fu.night = n; futs.append(fu)
        if last: submitted_all[n] = True
        cleanup(futs)
    while futs:
        time.sleep(5); cleanup(futs)
    cleanup(futs)
print('DONE', flush=True)
