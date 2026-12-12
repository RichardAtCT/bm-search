"""Astrometry of a confirmed mover on one night: independent half-night shift-and-stacks
(MPC asks for >= 2 independent stacks per night), each fitted with a fixed-width Gaussian.
usage: astrom.py FIELD NIGHT CCD RA DEC MJD vE vN TAG [--nsub 2] [--win 6]
Appends rows to out/astrometry.csv: tag, night, sub, mjd (exposure-weighted mid time of the
sub-stack, UTC), ra, dec, sigma_ra_as, sigma_dec_as (fit errors), snr, n_exp."""
import sys, os, json, argparse, shutil
import numpy as np, pandas as pd
from scipy import ndimage, optimize
sys.path.insert(0, os.path.dirname(__file__))
import dl, track, run_field_needed as rfn
import concurrent.futures as cf
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument('field'); ap.add_argument('night'); ap.add_argument('ccd', type=int)
for k in ['ra', 'dec', 'mjd', 'vE', 'vN']: ap.add_argument(k, type=float)
ap.add_argument('tag'); ap.add_argument('--nsub', type=int, default=2); ap.add_argument('--win', type=int, default=6)
ap.add_argument('--dv', type=float, default=0.3)
a = ap.parse_args()
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ex = pd.read_csv(f'{ROOT}/out/{a.field}/exposures.csv'); ex = ex[ex.caldat == a.night]
sd_ = f'{ROOT}/scratch/astrom_{a.tag}_{a.night}'; os.makedirs(sd_, exist_ok=True)
need = rfn.needed(ex, a.ccd)
with cf.ThreadPoolExecutor(24) as pool:
    fs = [pool.submit(dl.get, m, j, f'{sd_}/{m}_{j:02d}.fits.fz') for m, j in need]
    files = [f.result() for f in fs]
files = [f for f in files if f]
track.DMIN = 30
P = track.prepare(files, nfake=0, target=a.ccd)
D, W, t, sig, wref, tmid, J = P['D'], P['W'], P['t_hr'], P['sig'], P['wref'], P['tmid'], np.array(P['J'])
dt = (tmid - a.mjd)*24
ra = a.ra + a.vE*dt/3600/np.cos(np.radians(a.dec)); de = a.dec + a.vN*dt/3600
X, Y = wref.all_world2pix(ra, de, 0); xb, yb = (X - 0.5)/2, (Y - 0.5)/2
ny, nx = D.shape[1:]
assert 0 <= xb < nx and 0 <= yb < ny, 'prediction off the stacked CCD'
v0 = np.linalg.solve(J, [a.vE, a.vN]); step = P['step']
m = a.win + int(np.ceil(np.hypot(*v0)*np.abs(t).max())) + 12
y0, y1, x0, x1 = max(int(yb)-m, 0), min(int(yb)+m+1, ny), max(int(xb)-m, 0), min(int(xb)+m+1, nx)
Dc, Wc = D[:, y0:y1, x0:x1], W[:, y0:y1, x0:x1]
g2 = (track.gauss_psf(sig)**2).sum()
def snmap(S, Ws):
    return ndimage.gaussian_filter(S, sig, mode='constant')/np.sqrt(np.maximum(g2*ndimage.gaussian_filter(Ws, sig/np.sqrt(2), mode='constant'), 1e-12))
cy, cx = int(yb) - y0, int(xb) - x0
dvp = np.abs(np.linalg.solve(J, [a.dv, 0])).max()
best = (-1, None, None)
for dx in np.arange(-dvp, dvp + 1e-9, step/2):
    for dy in np.arange(-dvp, dvp + 1e-9, step/2):
        v = v0 + [dx, dy]
        sn = snmap(*track.shift_stack(Dc, Wc, t, v, 0))
        sub = sn[cy-a.win:cy+a.win+1, cx-a.win:cx+a.win+1]
        j = np.unravel_index(np.argmax(sub), sub.shape)
        if sub[j] > best[0]: best = (float(sub[j]), v, (j[0] + cy - a.win, j[1] + cx - a.win))
snr_all, v, (py, px) = best

def gfit(S, Ws, py, px, r=4):
    I = np.where(Ws > 0, S/np.maximum(Ws, 1e-12), 0); E = 1/np.sqrt(np.maximum(Ws, 1e-12))
    ys, xs = np.mgrid[py-r:py+r+1, px-r:px+r+1]
    ok = (ys >= 0) & (ys < I.shape[0]) & (xs >= 0) & (xs < I.shape[1])
    ys, xs = ys[ok], xs[ok]; z, e = I[ys, xs], E[ys, xs]
    f = lambda c, A, X0, Y0, B: A*np.exp(-((c[0]-X0)**2 + (c[1]-Y0)**2)/(2*sig**2)) + B
    p, C = optimize.curve_fit(f, (xs, ys), z, p0=[max(z.max(), 1e-6), px, py, 0], sigma=e, absolute_sigma=False)
    return p, np.sqrt(np.diag(C))

rows = []
order = np.argsort(t); chunks = np.array_split(order, a.nsub)
stamps = []
for k, idx in enumerate(chunks):
    msk = np.zeros(len(t), bool); msk[idx] = True
    # exposure weight at the object's track ~ median weight of that exposure in the cutout
    wk = np.array([np.median(Wc[i][Wc[i] > 0]) if (Wc[i] > 0).any() else 0 for i in idx])
    tk = float(np.sum(wk*t[idx])/np.sum(wk))
    S, Ws = track.shift_stack(Dc[msk], Wc[msk], t[msk] - tk, v, 0)
    # object position at tk relative to stack reference (t=0): integer shifts were taken relative to tk
    py_k, px_k = py + v[1]*tk, px + v[0]*tk
    sn = snmap(S, Ws); iy, ix = int(round(py_k)), int(round(px_k))
    sub = sn[iy-2:iy+3, ix-2:ix+3]; j = np.unravel_index(np.argmax(sub), sub.shape)
    iy, ix = iy - 2 + j[0], ix - 2 + j[1]
    p, e = gfit(S, Ws, iy, ix)
    rr, dd = wref.all_pix2world((p[1] + x0)*2 + 0.5, (p[2] + y0)*2 + 0.5, 0)
    # pixel errors -> arcsec (binned pixel = 2 native pixels)
    sc = np.sqrt(abs(np.linalg.det(wref.pixel_scale_matrix)))*3600*2
    rows.append(dict(tag=a.tag, field=a.field, night=a.night, sub=k, n_exp=int(msk.sum()), mjd=float(tmid + tk/24),
                     ra=float(rr), dec=float(dd), sigma_x_as=float(e[1]*sc), sigma_y_as=float(e[2]*sc), snr=float(sn[iy, ix]),
                     snr_full=snr_all, vE=float((J @ v)[0]), vN=float((J @ v)[1])))
    stamps.append((np.where(Ws > 0, S/np.maximum(Ws, 1e-12), 0), iy, ix, f'stack {k+1}/{a.nsub} S/N {sn[iy, ix]:.1f}'))
df = pd.DataFrame(rows); print(df.to_string())
fn = f'{ROOT}/out/astrometry.csv'
df.to_csv(fn, mode='a', header=not os.path.exists(fn), index=False)
fig, ax = plt.subplots(1, len(stamps), figsize=(2.6*len(stamps), 2.8))
for axx, (im, iy, ix, ti) in zip(np.atleast_1d(ax), stamps):
    r = 15; s = 1.4826*np.median(np.abs(im - np.median(im))); c = np.pad(im, r)[iy:iy+2*r+1, ix:ix+2*r+1]
    axx.imshow(c, origin='lower', cmap='gray', vmin=-3*s, vmax=6*s); axx.set_title(ti, fontsize=8); axx.set_xticks([]); axx.set_yticks([])
fig.suptitle(f'{a.tag} {a.field} {a.night}', fontsize=9)
os.makedirs(f'{ROOT}/out/astrom_stamps', exist_ok=True)
plt.savefig(f'{ROOT}/out/astrom_stamps/{a.tag}_{a.night}.png', dpi=90, bbox_inches='tight')
# record the astrometric reference used by the DECam Community Pipeline
from astropy.io import fits
h = fits.getheader(files[0], 1) if files[0].endswith('.fz') else None
keys = {k: h.get(k) for k in ['WCSCAL', 'WCSCAT', 'ASTRMCAT', 'SCAMPREF', 'PLVER', 'SCAMPCHI', 'WCSDRA', 'WCSDDEC'] if h is not None and k in h}
print('WCS header:', json.dumps(keys, default=str))
shutil.rmtree(sd_, ignore_errors=True)
