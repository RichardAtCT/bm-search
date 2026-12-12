"""Targeted check of a candidate on one CCD-night: local shift-and-stack search around a predicted
position and rate, plus a postage-stamp PNG (stack at best rate, static stack, two half stacks).
usage: forced.py FIELD NIGHT CCD RA DEC MJD vE vN [--win 40] [--dv 0.5] [--tag name]
RA/DEC at MJD, rates in arcsec/hr; predicted position = linear motion to the night's mid time."""
import sys, os, glob, json, argparse, shutil
import numpy as np, pandas as pd
from scipy import ndimage
sys.path.insert(0, os.path.dirname(__file__))
import dl, track
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument('field'); ap.add_argument('night'); ap.add_argument('ccd', type=int)
for k in ['ra', 'dec', 'mjd', 'vE', 'vN']: ap.add_argument(k, type=float)
ap.add_argument('--win', type=int, default=40); ap.add_argument('--dv', type=float, default=0.5); ap.add_argument('--tag', default='cand')
a = ap.parse_args()
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ex = pd.read_csv(f'{ROOT}/out/{a.field}/exposures.csv'); ex = ex[ex.caldat == a.night]
sd_ = f'{ROOT}/scratch/forced_{a.field}_{a.night}_{a.ccd}'
full = f'{ROOT}/scratch/{a.field}_{a.night}'
if os.path.isdir(full) and all(os.path.exists(f'{full}/{m}.fz') for m in ex.md5sum):
    # whole exposures already on disk from run_field: use the target CCD plus its neighbours
    import run_field_needed as rfn
    need = rfn.needed(ex, a.ccd)
    files = [f'{full}/{m}.fz#{j}' for m, j in need]
else:
    files = [p for p in dl.get_many(ex.md5sum.tolist(), a.ccd, sd_, threads=16) if p]
track.DMIN = 30
P = track.prepare(files, nfake=0, target=a.ccd)
D, W, t, sig, wref, tmid, J = P['D'], P['W'], P['t_hr'], P['sig'], P['wref'], P['tmid'], np.array(P['J'])
dt = (tmid - a.mjd)*24
ra = a.ra + a.vE*dt/3600/np.cos(np.radians(a.dec)); de = a.dec + a.vN*dt/3600
X, Y = wref.all_world2pix(ra, de, 0); xb, yb = (X - 0.5)/2, (Y - 0.5)/2
ny, nx = D.shape[1:]
out = dict(field=a.field, night=a.night, ccd=a.ccd, pred_x=float(xb), pred_y=float(yb), inside=bool(0 <= xb < nx and 0 <= yb < ny))
if out['inside']:
    v0 = np.linalg.solve(J, [a.vE, a.vN]); step = P['step']
    m = a.win + int(np.ceil(np.hypot(*v0)*np.abs(t).max())) + 10
    y0, y1, x0, x1 = max(int(yb)-m, 0), min(int(yb)+m+1, ny), max(int(xb)-m, 0), min(int(xb)+m+1, nx)
    Dc, Wc = D[:, y0:y1, x0:x1], W[:, y0:y1, x0:x1]
    g2 = (track.gauss_psf(sig)**2).sum()
    dvp = np.abs(np.linalg.solve(J, [a.dv, 0])).max()
    best = (-1, None)
    for dx in np.arange(-dvp, dvp + 1e-9, step):
        for dy in np.arange(-dvp, dvp + 1e-9, step):
            v = v0 + [dx, dy]
            S, Ws = track.shift_stack(Dc, Wc, t, v, 0)
            sn = ndimage.gaussian_filter(S, sig, mode='constant')/np.sqrt(np.maximum(g2*ndimage.gaussian_filter(Ws, sig/np.sqrt(2), mode='constant'), 1e-12))
            cy, cx = int(yb) - y0, int(xb) - x0
            sub = sn[max(cy-a.win, 0):cy+a.win+1, max(cx-a.win, 0):cx+a.win+1]
            j = np.unravel_index(np.argmax(sub), sub.shape)
            if sub[j] > best[0]: best = (float(sub[j]), v, (j[0] + max(cy-a.win, 0), j[1] + max(cx-a.win, 0)), sn)
    snr, v, (py, px), sn = best
    out.update(max_snr_raw=snr, off_x_px=int(px - (int(xb)-x0)), off_y_px=int(py - (int(yb)-y0)), vE=float((J @ v)[0]), vN=float((J @ v)[1]))
    rr, dd = wref.all_pix2world((px + x0)*2 + 0.5, (py + y0)*2 + 0.5, 0); out.update(ra=float(rr), dec=float(dd), mjd=float(tmid))
    # stamps
    h1 = t < np.median(t)
    def stk(mask, vv):
        S, Ws = track.shift_stack(Dc[mask], Wc[mask], t[mask], vv, 0)
        return np.where(Ws > 0, S/np.maximum(Ws, 1e-12), 0)
    r = 15
    fig, ax = plt.subplots(1, 4, figsize=(10, 2.8))
    for axx, (im, ti) in zip(ax, [(stk(np.ones_like(h1), v), 'tracked stack'), (stk(np.ones_like(h1), v*0), 'static stack'),
                                  (stk(h1, v), 'first half'), (stk(~h1, v), 'second half')]):
        s = 1.4826*np.median(np.abs(im - np.median(im))); c = np.pad(im, r)[py:py+2*r+1, px:px+2*r+1]
        axx.imshow(c, origin='lower', cmap='gray', vmin=-3*s, vmax=6*s); axx.set_title(ti, fontsize=8); axx.set_xticks([]); axx.set_yticks([])
    fig.suptitle(f'{a.tag} {a.field} {a.night} ccd{a.ccd}  S/N(raw)={snr:.1f}', fontsize=9)
    os.makedirs(f'{ROOT}/out/{a.field}/stamps', exist_ok=True)
    plt.savefig(f'{ROOT}/out/{a.field}/stamps/{a.tag}_{a.night}_c{a.ccd}.png', dpi=90, bbox_inches='tight')
print(json.dumps(out))
with open(f'{ROOT}/out/{a.field}/forced.jsonl', 'a') as f: f.write(json.dumps(dict(out, tag=a.tag)) + '\n')
shutil.rmtree(sd_, ignore_errors=True)
