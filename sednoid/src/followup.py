"""Forced follow-up of a lead on another night: picks exposures near the predicted position, the CCD that
contains it, and runs forced.py. usage: followup.py TAG NIGHT BAND RA0 DEC0 MJD0 vE vN [--maxexp 40]"""
import sys, os, glob, subprocess, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import run_field_needed as rfn
tag, night, band = sys.argv[1:4]; ra0, de0, m0, vE, vN = map(float, sys.argv[4:9])
maxexp = int(sys.argv[sys.argv.index('--maxexp')+1]) if '--maxexp' in sys.argv else 40
ROOT = rfn.ROOT
idx = pd.concat([pd.read_parquet(f) for f in glob.glob(f'{ROOT}/data/raw/decam_instcal_*.parquet')])
idx = idx[idx.archive_filename.str.contains('_ooi_') & (idx.caldat == night)]
idx = idx[idx.ifilter.str.split().str[0] == band]
idx = idx.sort_values('archive_filename').drop_duplicates('dateobs_center', keep='last')
idx['mjd'] = pd.to_datetime(idx.dateobs_center).map(lambda t: t.to_julian_date() - 2400000.5)
dt = (idx.mjd.mean() - m0)*24
pra = ra0 + vE*dt/3600/np.cos(np.radians(de0)); pde = de0 + vN*dt/3600
cd = np.cos(np.radians(pde))
def ccd_of(e):
    dx = (pra - e.ra_center)*cd - rfn.OFF.dx.values; dy = (pde - e.dec_center) - rfn.OFF.dy.values
    k = np.nonzero((abs(dx) < rfn.HX - 0.002) & (abs(dy) < rfn.HY - 0.002))[0]
    return int(rfn.OFF.index[k[0]]) if len(k) else -1
idx['ccd'] = [ccd_of(e) for e in idx.itertuples()]
print(night, band, 'exposures', len(idx), 'pred', round(pra, 5), round(pde, 5), 'ccd counts', idx.ccd.value_counts().head(3).to_dict())
best = idx.ccd[idx.ccd > 0].mode()
if not len(best): sys.exit('not on any CCD')
c = int(best.iloc[0]); sel = idx[idx.ccd == c].sort_values('mjd')
if len(sel) > maxexp: sel = sel.iloc[np.round(np.linspace(0, len(sel)-1, maxexp)).astype(int)]
fld = f'fu_{tag}_{night}'; od = f'{ROOT}/out/{fld}'; os.makedirs(od, exist_ok=True)
sel.drop(columns=['mjd', 'ccd']).to_csv(f'{od}/exposures.csv', index=False)
print('using ccd', c, 'with', len(sel), 'exposures')
subprocess.run([sys.executable, f'{ROOT}/src/forced.py', fld, night, str(c), str(ra0), str(de0), str(m0), str(vE), str(vN),
                '--win', '40', '--dv', '0.4', '--tag', tag])
