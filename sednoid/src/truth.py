"""Truth test: find known distant objects (SkyBoT, then JPL Horizons for position + 3-sigma error)
in a field-night, run the tracker on their CCDs with dmin=30 au, and report recovery.
usage: truth.py FIELD RA DEC BAND NIGHT"""
import sys, os, io, json, subprocess, requests, re
import numpy as np, pandas as pd
from astropy.time import Time
sys.path.insert(0, os.path.dirname(__file__))
import dl
from astropy.io import fits
from astropy.wcs import WCS

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
field, ra0, dec0, band, night = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4], sys.argv[5]
tf = f'{field}_truth'; od = f'{ROOT}/out/{tf}'; os.makedirs(od, exist_ok=True)
# exposures (same selection as run_field)
subprocess.run([sys.executable, f'{ROOT}/src/run_field.py', tf, str(ra0), str(dec0), band, night, '--ccds', '0-0'], check=True)
ex = pd.read_csv(f'{od}/exposures.csv').sort_values('dateobs_center')
tmid = Time(pd.to_datetime(ex.dateobs_center, format='ISO8601').mean())
url = ("https://ssp.imcce.fr/webservices/skybot/api/conesearch.php"
       f"?-ep={tmid.jd}&-ra={ra0}&-dec={dec0}&-rd=1.15&-mime=text&-output=basic&-loc=807&-filter=0&-objFilter=111&-refsys=EQJ2000")
txt = requests.get(url, timeout=180).text
objs = []
for l in txt.splitlines():
    if l.startswith('#') or not l.strip(): continue
    p = [x.strip() for x in l.split('|')]
    if not re.search('KBO|Centaur', p[4]) or float(p[11]) < 25: continue
    objs.append(dict(num=p[0], name=p[1], V_skybot=float(p[5]), dh=float(p[11])))
rows = []
mref = ex.md5sum.iloc[len(ex)//2]
q = {"outfields": ["hdu:ra_center", "hdu:dec_center", "hdu:hdu_idx"], "search": [["md5sum", mref]]}
# CCD centres from the DECam layout (offsets measured on one archive exposure; fixed instrument rotation)
L = pd.read_csv(f'{ROOT}/data/decam_ccd_offsets.csv')
pra, pdec = ex.ra_center.iloc[len(ex)//2], ex.dec_center.iloc[len(ex)//2]
H = pd.DataFrame({'hdu:hdu_idx': L['hdu:hdu_idx'], 'hdu:dec_center': pdec + L.dy, 'hdu:ra_center': pra + L.dx/np.cos(np.radians(pdec + L.dy))})
for o in objs:
    cmd = o['num'] if o['num'] not in ('-', '') else o['name']
    hz = requests.get("https://ssd.jpl.nasa.gov/api/horizons.api", params=dict(
        format='text', COMMAND=f"'{cmd}'", MAKE_EPHEM='YES', EPHEM_TYPE='OBSERVER', CENTER="'807'",
        TLIST=f"'{tmid.jd}'", QUANTITIES="'1,3,9,36'", ANG_FORMAT='DEG', CSV_FORMAT='YES', OBJ_DATA='NO'), timeout=120).text
    m = re.search(r'\$\$SOE\n(.*)\n\$\$EOE', hz)
    if not m: continue
    f = [x.strip() for x in m.group(1).split(',')]
    try:
        ra, de, dra, ddec, V = float(f[3]), float(f[4]), float(f[5]), float(f[6]), float(f[7])
        smaa = float(f[9]) if f[9] not in ('n.a.', '') else np.nan
    except Exception:
        continue
    d = np.hypot((H['hdu:ra_center'] - ra)*np.cos(np.radians(de)), H['hdu:dec_center'] - de)
    ext = int(H.loc[d.idxmin(), 'hdu:hdu_idx']) + 1
    rows.append(dict(o, ra=ra, dec=de, vE=dra, vN=ddec, V=V, err3s_as=smaa, ext=ext, mjd=tmid.mjd))
T = pd.DataFrame(rows)
T = T[(T.err3s_as.fillna(999) < 20) | T.name.str.match(r'^\d')]
print(T.to_string())
T.to_csv(f'{od}/truth_objects.csv', index=False)
# check pixel position on the CCD with one header, then run tracker on each CCD
keep = []
hdrs = {}
def wcs_of(e):
    if e not in hdrs:
        p = dl.get(mref, e, f'/tmp/truthhdr_{mref[:8]}_{e}.fz')
        hdrs[e] = WCS(fits.open(p)[1].header) if p else None
    return hdrs[e]
T['ext'] = -1
for i, r in T.iterrows():
    d = np.hypot((H['hdu:ra_center'] - r.ra)*np.cos(np.radians(r.dec)), H['hdu:dec_center'] - r.dec)
    for e in (H.loc[d.sort_values().index, 'hdu:hdu_idx'].astype(int) + 1).tolist()[:8]:
        w = wcs_of(e)
        if w is None: continue
        X, Y = w.all_world2pix(r.ra, r.dec, 0)
        if (30 < X < 2016) and (30 < Y < 4064):
            T.loc[i, 'ext'] = e; keep.append(e); print(r['name'], 'ext', e, round(float(X)), round(float(Y))); break
    else:
        print(r['name'], 'not on any nearby CCD')
T = T[T.ext > 0]; T.to_csv(f'{od}/truth_objects.csv', index=False)
for e in sorted(set(keep)):
    subprocess.run([sys.executable, f'{ROOT}/src/run_field.py', tf, str(ra0), str(dec0), band, night, '--ccds', f'{e}-{e}', '--dmin', '30', '--workers', '1'])
# recovery
res = []
for r in T.itertuples():
    pre = f'{od}/{night}_c{r.ext:02d}'
    if not os.path.exists(pre + '_cand.csv'): continue
    s = json.load(open(pre + '_stats.json'))
    try: c = pd.read_csv(pre + '_cand.csv')
    except Exception: c = pd.DataFrame()
    dt = (s['mjd_mid'] - r.mjd)*24
    rr = r.ra + r.vE*dt/3600/np.cos(np.radians(r.dec)); dd = r.dec + r.vN*dt/3600
    if len(c):
        c['sep'] = np.hypot((c.ra - rr)*np.cos(np.radians(dd)), c.dec - dd)*3600
        c['dv'] = np.hypot(c.vE_as_hr - r.vE, c.vN_as_hr - r.vN)
        b = c.sort_values('sep').iloc[0]
        res.append(dict(name=r.name, V=r.V, dh=r.dh, ext=r.ext, sep_as=b.sep, dv=b.dv, snr=b.snr, mag=b.mag,
                        recovered=bool(b.sep < 3 + (r.err3s_as if np.isfinite(r.err3s_as) else 0) and b.dv < 0.4 and b.snr >= 5)))
R = pd.DataFrame(res); print(R.to_string()); R.to_csv(f'{od}/truth_recovery.csv', index=False)
