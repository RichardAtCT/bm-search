"""Digital tracking (shift-and-stack) of one DECam CCD over one night.

Input: list of single-CCD instcal FITS files (same CCD, same night, same band).
Output: candidate list, fake-recovery table, and per-CCD stats (as parquet/json).

Pixel units below are 2x2-binned DECam pixels (0.526 arcsec) unless named *_unb.
Rates: *_px_hr are binned pixels per hour; *_as_hr are arcsec per hour.
"""
import json, os, sys, time
import numpy as np, pandas as pd
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from scipy import ndimage
from scipy.interpolate import RegularGridInterpolator
import warnings
warnings.simplefilter('ignore', FITSFixedWarning)
sys.path.insert(0, os.path.dirname(__file__))
from rates import rate_cloud

ZP = 30.0
BIN = 2
CLIP = 50.0  # hard clip (sigma); cosmic rays handled by a sharpness test below
CR_SIG, CR_SHARP = 5.0, 0.75
FAST_SNR, PERSIST_PX = 5.0, 2
NOMINAL_ZP = {'g': 24.8, 'r': 25.0, 'i': 24.9, 'z': 24.6, 'VR': 25.2}  # per-second ADU, approximate
DMIN, DMAX = 50., 1000.
STATIC_SNR = 15.0  # template matched-filter S/N above which pixels are masked
EDGE = 15  # heliocentric distance range searched (au)  # per-exposure difference clip (sigma) against cosmic rays/artefacts


def _ext(f):
    """CCD (HDU index) of a file: 'path/md5_EXT.fits.fz' or 'path/md5.fz#EXT' (one HDU of a full file)."""
    try:
        if '#' in f: return int(f.split('#')[1])
        return int(os.path.basename(f).split('_')[1].split('.')[0])
    except Exception: return None


def _md5(f):
    return os.path.basename(f.split('#')[0]).split('_')[0].split('.')[0]


def load(files, target=None):
    """Read binned CCD images grouped by exposure (file names md5_EXT.fits.fz).
    Each exposure gets a list of (image, wcs) pairs, so dithered exposures can fill the
    reference CCD footprint from neighbouring CCDs. meta['wcs'] is the target CCD's WCS (or None)."""
    groups = {}
    for f in files: groups.setdefault(_md5(f), []).append(f)
    ims, meta = [], []
    for md5, fl in groups.items():
        fl = sorted(fl, key=lambda f: _ext(f) != target)  # target CCD first
        parts, m = [], None
        for f in fl:
            path, hx = (f.split('#')[0], int(f.split('#')[1])) if '#' in f else (f, 1)
            with fits.open(path) as h:
                p, c = h[0].header, h[hx].header
                d = h[hx].data.astype(np.float32)
            ny, nx = d.shape
            d = d[:ny//BIN*BIN, :nx//BIN*BIN].reshape(ny//BIN, BIN, nx//BIN, BIN).sum(axis=(1, 3))  # sum keeps total flux
            if len(fl) > 1: d -= np.nanmedian(d[::4, ::4])  # per-CCD sky before combining CCDs
            w = WCS(c); parts.append((d, w))
            if m is None:
                mjd = p['MJD-OBS'] + p['EXPTIME']/2/86400
                scale = 10**(0.4*(ZP - p['MAGZERO'])) if p.get('MAGZERO') else np.nan
                is_t = (target is None) or (_ext(f) == target)
                m = dict(file=os.path.basename(f), mjd=mjd, exptime=p['EXPTIME'], magzero=p.get('MAGZERO'),
                         fwhm_unb=c.get('FWHM'), scale=scale, wcs=w if is_t else None, shape=d.shape,
                         sat=c.get('SATURATA', 4e4), band=str(p.get('FILTER', 'r')).split()[0])
        ims.append(parts); meta.append(m)
    return ims, meta


def align(ims, meta, iref):
    """Resample every exposure (all its CCDs) onto the binned pixel grid of the target CCD in exposure iref."""
    ny, nx = meta[iref]['shape']
    wref = meta[iref]['wcs']
    gy = np.arange(0, ny + 32, 32).clip(max=ny-1); gx = np.arange(0, nx + 32, 32).clip(max=nx-1)
    GX, GY = np.meshgrid(gx, gy)
    ra, dec = wref.all_pix2world(GX*BIN + 0.5, GY*BIN + 0.5, 0)
    yy, xx = np.mgrid[0:ny, 0:nx]
    pts = np.c_[yy.ravel(), xx.ravel()]
    out = []
    for parts in ims:
        acc = np.full((ny, nx), np.nan, np.float32)
        for im, w in parts:
            X, Y = w.all_world2pix(ra, dec, 0)
            Xb, Yb = (X - 0.5)/BIN, (Y - 0.5)/BIN
            if Xb.max() < -2 or Yb.max() < -2 or Xb.min() > im.shape[1]+1 or Yb.min() > im.shape[0]+1: continue
            fx = RegularGridInterpolator((gy, gx), Xb); fy = RegularGridInterpolator((gy, gx), Yb)
            mx = fx(pts).reshape(ny, nx); my = fy(pts).reshape(ny, nx)
            a = ndimage.map_coordinates(im, [my, mx], order=1, cval=np.nan, mode='constant')
            fill = np.isnan(acc); acc[fill] = a[fill]
        out.append(acc)
    return np.array(out)


def gauss_psf(sig, r=None):
    r = r or int(np.ceil(3*sig))
    y, x = np.mgrid[-r:r+1, -r:r+1]
    g = np.exp(-(x**2 + y**2)/(2*sig**2)); return g/g.sum()


def inject(cube, t_hr, fakes, sig):
    """Add Gaussian PSFs (flux in ZP=30 units) moving linearly; cube already flux-scaled."""
    ny, nx = cube.shape[1:]
    r = int(np.ceil(4*sig))
    for f in fakes:
        for k in range(cube.shape[0]):
            x = f['x0'] + f['vx']*t_hr[k]; y = f['y0'] + f['vy']*t_hr[k]
            ix, iy = int(round(x)), int(round(y))
            if ix < r or iy < r or ix >= nx-r or iy >= ny-r: continue
            yy, xx = np.mgrid[iy-r:iy+r+1, ix-r:ix+r+1]
            g = np.exp(-((xx-x)**2 + (yy-y)**2)/(2*sig**2)); g *= f['flux']/(2*np.pi*sig**2)
            cube[k, iy-r:iy+r+1, ix-r:ix+r+1] += g


def rate_grid(J_inv, ra, dec, mjd, span_hr, step_frac=1.5):
    """Lattice of binned-pixel rates covering the plausible-rate cloud."""
    r_as, d = rate_cloud(ra, dec, mjd, dmin=DMIN, dmax=DMAX)
    r_px = r_as @ J_inv.T  # (E,N) arcsec/hr -> (x,y) px/hr
    step = step_frac/span_hr
    lo, hi = r_px.min(0) - step, r_px.max(0) + step
    gx = np.arange(lo[0], hi[0] + step, step); gy = np.arange(lo[1], hi[1] + step, step)
    G = np.array(np.meshgrid(gx, gy)).reshape(2, -1).T
    from scipy.spatial import cKDTree
    dist, _ = cKDTree(r_px).query(G)
    return G[dist <= step], step


def shift_stack(D, W, t_hr, v, pad):
    """Weighted mean of D_k shifted by -v*t_k (integer pixels). Returns (S, Wsum) on padded-free grid."""
    K, ny, nx = D.shape
    S = np.zeros((ny, nx), np.float32); Ws = np.zeros((ny, nx), np.float32)
    for k in range(K):
        dx = int(round(v[0]*t_hr[k])); dy = int(round(v[1]*t_hr[k]))
        # output pixel (y,x) samples D_k at (y+dy, x+dx)
        ys0, ys1 = max(0, -dy), min(ny, ny-dy); xs0, xs1 = max(0, -dx), min(nx, nx-dx)
        S[ys0:ys1, xs0:xs1] += D[k, ys0+dy:ys1+dy, xs0+dx:xs1+dx]
        Ws[ys0:ys1, xs0:xs1] += W[k, ys0+dy:ys1+dy, xs0+dx:xs1+dx]
    return S, Ws


def prepare(files, nfake=25, seed=0, target=None):
    t0 = time.time()
    ims, meta = load(files, target)
    relmode = not any(np.isfinite(m['scale']) for m in meta)  # old CP versions: no MAGZERO
    if not relmode:
        good = [i for i, m in enumerate(meta) if np.isfinite(m['scale'])]
        ims = [ims[i] for i in good]; meta = [meta[i] for i in good]
    order = np.argsort([m['mjd'] for m in meta]); ims = [ims[i] for i in order]; meta = [meta[i] for i in order]
    mjd = np.array([m['mjd'] for m in meta]); tmid = mjd.mean(); t_hr = (mjd - tmid)*24
    has_t = np.array([m['wcs'] is not None for m in meta])
    iref = int(np.argmin(np.where(has_t, abs(mjd - tmid), np.inf)))
    cube = align(ims, meta, iref); del ims
    cov = np.isfinite(cube).mean(axis=(1, 2))
    keep = cov > 0.2
    if not keep.all():
        iref_t = meta[iref]['file']
        cube = cube[keep]; meta = [m for m, k in zip(meta, keep) if k]
        mjd = mjd[keep]; t_hr = t_hr[keep]; iref = [m['file'] for m in meta].index(iref_t)
    if relmode:
        # relative photometric scale from bright unsaturated star pixels vs the reference frame,
        # absolute level from a nominal DECam per-second ADU zero point (approximate, +-0.2 mag)
        sky0 = np.nanmedian(cube.reshape(len(cube), -1)[:, ::7], axis=1); cube -= sky0[:, None, None]
        ref = cube[iref]; rs = 1.4826*np.nanmedian(np.abs(ref[::5, ::5]))
        sel = (ref > 50*rs) & (ref < 0.3*meta[iref]['sat']) & np.all(np.isfinite(cube), axis=0)
        rat = np.array([np.nanmedian(c[sel]/ref[sel]) for c in cube], np.float32)
        band = meta[iref].get('band', 'r')
        zp = NOMINAL_ZP.get(band, 25.0) + 2.5*np.log10(meta[iref]['exptime'])
        sc = (10**(0.4*(ZP - zp))/rat).astype(np.float32)
        cube *= sc[:, None, None]
        for m, z in zip(meta, zp - 2.5*np.log10(rat)): m['magzero'] = float(z)
    else:
        sc = np.array([m['scale'] for m in meta], np.float32)
        cube *= sc[:, None, None]
        sky = np.nanmedian(cube.reshape(len(cube), -1)[:, ::7], axis=1); cube -= sky[:, None, None]
    fwhm_b = np.nanmedian([m['fwhm_unb'] for m in meta if m['fwhm_unb']])/BIN
    sig = fwhm_b/2.355
    wref = meta[iref]['wcs']; ny, nx = cube.shape[1:]
    cx, cy = nx/2, ny/2
    ra0, de0 = wref.all_pix2world(cx*BIN+0.5, cy*BIN+0.5, 0)
    rx = wref.all_pix2world((cx+1)*BIN+0.5, cy*BIN+0.5, 0); ry = wref.all_pix2world(cx*BIN+0.5, (cy+1)*BIN+0.5, 0)
    cosd = np.cos(np.radians(de0))
    J = np.array([[(rx[0]-ra0)*cosd, (ry[0]-ra0)*cosd], [rx[1]-de0, ry[1]-de0]])*3600  # arcsec per px: [E;N] x [x,y]
    J_inv = np.linalg.inv(J)
    span = t_hr.max() - t_hr.min()
    rates, step = rate_grid(J_inv, float(ra0), float(de0), tmid, span)
    # fakes
    rng = np.random.default_rng(seed + int(tmid*10) % 100000)
    sel = rng.integers(0, len(rates), nfake)
    mags = rng.uniform(22.5, 26.5, nfake)
    fakes = [dict(fid=i, x0=rng.uniform(40, nx-40), y0=rng.uniform(40, ny-40), vx=rates[s][0]+rng.uniform(-step/2, step/2),
                  vy=rates[s][1]+rng.uniform(-step/2, step/2), mag=mags[i], flux=10**(0.4*(ZP-mags[i]))) for i, s in enumerate(sel)]
    inject(cube, t_hr, fakes, sig)
    # template and differences
    T = np.nanmedian(cube, axis=0)
    D = cube - T[None]; del cube
    sd = np.array([1.4826*np.nanmedian(np.abs(d[::3, ::3] - np.nanmedian(d[::3, ::3]))) for d in D], np.float32)
    bad = ~np.isfinite(D) | (np.abs(D) > CLIP*sd[:, None, None])
    # large-scale background residuals (twilight/moon gradients, scattered light): subtract a
    # coarse block-median surface from each difference image
    BS = 32
    for k in range(len(D)):
        dk = np.where(bad[k] | (np.abs(np.nan_to_num(D[k])) > 5*sd[k]), np.nan, D[k])
        by, bx = ny//BS, nx//BS
        blk = np.nanmedian(dk[:by*BS, :bx*BS].reshape(by, BS, bx, BS), axis=(1, 3))
        blk = np.nan_to_num(ndimage.median_filter(np.nan_to_num(blk), 3))
        surf = ndimage.zoom(blk, (ny/by, nx/bx), order=1)[:ny, :nx]
        if surf.shape != D[k].shape:
            surf = np.pad(surf, ((0, ny-surf.shape[0]), (0, nx-surf.shape[1])), mode='edge')
        D[k] -= surf
    sd = np.array([1.4826*np.nanmedian(np.abs(d[::3, ::3] - np.nanmedian(d[::3, ::3]))) for d in D], np.float32)
    # cosmic rays / hot single pixels: bright and much sharper than the PSF
    for k in range(len(D)):
        dk = np.nan_to_num(D[k])
        nb = (ndimage.uniform_filter(dk, 3)*9 - dk)/8
        cr = (dk > CR_SIG*sd[k]) & ((dk - nb) > CR_SHARP*dk)
        cr |= (dk < -CR_SIG*sd[k]) & ((nb - dk) > CR_SHARP*(-dk))
        bad[k] |= ndimage.binary_dilation(cr)
    # pixels with excess temporal scatter (bad columns, persistence, bleed trails)
    Dn = np.where(bad, np.nan, D/sd[:, None, None])
    # low percentile of |D| so that a slow mover sitting on a pixel for part of the night does not
    # mark it hot; bad pixels/columns are high in most exposures (30th pct of |N(0,1)| = 0.385)
    tsd = np.nanpercentile(np.abs(Dn), 30, axis=0)/0.385; del Dn
    colfrac = np.nanmean(tsd > 1.5, axis=0)
    # column rule relative to the typical column (the noise in tsd itself scales as 1/sqrt(n))
    colthr = max(0.15, 3*float(np.nanmedian(colfrac)))
    # mask around bright/saturated template stars (poor subtraction)
    Tsd = 1.4826*np.nanmedian(np.abs(T - np.nanmedian(T)))
    bright = ndimage.binary_dilation(np.nan_to_num(T) > 3000*Tsd, iterations=6)
    # static sources: zero the weight where the template has a significant source (poor-subtraction zone).
    # A slow mover is in the median template too, so only call a source static if it is in both
    # the early-third and late-third templates (movers shift by >~FWHM between them)
    Ts = ndimage.gaussian_filter(np.nan_to_num(T), sig)/Tsd*np.sqrt(4*np.pi*sig**2)
    K3 = len(D)//3
    if K3 >= 3:
        def _ts(sl):
            Tk = T + np.nanmedian(D[sl], axis=0)
            return ndimage.gaussian_filter(np.nan_to_num(Tk, nan=0), sig)/Tsd*np.sqrt(4*np.pi*sig**2), np.isfinite(Tk)
        Te, fe = _ts(slice(0, K3)); Tl, fl = _ts(slice(len(D)-K3, len(D)))
        both = fe & fl
        Tmin = np.where(both, np.minimum(Te, Tl), np.where(fe, Te, np.where(fl, Tl, Ts)))
    else:
        Tmin = Ts
    st = Tmin > STATIC_SNR
    static = ndimage.binary_dilation(st, iterations=2) | bright
    nearsrc = ndimage.binary_dilation(Tmin > 5, iterations=2) | bright
    # noisy pixels: only compact hot pixels are masked (a bright slow mover also makes a patch noisy);
    # noisy patches around static sources are down-weighted below via tv
    hp = ~(tsd < 2.5)
    lab, n = ndimage.label(hp)
    if n:
        sz = ndimage.sum(hp, lab, index=np.arange(1, n+1))
        hp = np.isin(lab, np.nonzero(sz <= 3)[0] + 1)
    hot = hp | ndimage.binary_dilation(colfrac > colthr, iterations=1)[None, :]
    bad |= hot[None]
    bad |= static[None]
    edge = np.zeros_like(static); edge[:EDGE] = edge[-EDGE:] = True; edge[:, :EDGE] = edge[:, -EDGE:] = True
    w = (1/sd**2).astype(np.float32)
    # fast movers (main-belt asteroids, satellites): single-exposure detections that do not persist
    # in the neighbouring exposures are masked. Slow movers (<~5"/hr) persist between consecutive exposures.
    g2_ = 1/(4*np.pi*sig**2)
    vmax_px_hr = float(np.hypot(*np.asarray(rates).T).max())
    det = []
    for k in range(len(D)):
        dk = np.where(bad[k], 0, np.nan_to_num(D[k]))
        m = ndimage.gaussian_filter(dk, sig)/(sd[k]*np.sqrt(g2_))
        det.append(m > FAST_SNR)
    for k in range(len(D)):
        nbr = np.zeros_like(det[k])
        for j in (k-1, k+1):
            if 0 <= j < len(D):
                # allow for the motion of the fastest searched rate between the two exposures
                rp = PERSIST_PX + int(np.ceil(vmax_px_hr*abs(t_hr[j] - t_hr[k])))
                nbr |= ndimage.binary_dilation(det[j], iterations=rp)
        lab, n = ndimage.label(det[k])
        if n == 0: continue
        pers = ndimage.maximum(nbr, lab, index=np.arange(1, n+1)).astype(bool)
        fast = np.isin(lab, np.nonzero(~pers)[0] + 1)
        bad[k] |= ndimage.binary_dilation(fast, iterations=3)
    del det
    # per-pixel temporal scatter inflates the variance near sources (seeing-dependent residuals)
    tv = np.where(nearsrc, np.clip(np.nan_to_num(tsd, nan=1.0), 1.0, None), 1.0).astype(np.float32)**2
    W = np.where(bad, 0, w[:, None, None]/tv[None]).astype(np.float32)
    D = np.where(bad, 0, D*w[:, None, None]/tv[None]).astype(np.float32)
    return locals()


def run(files, outprefix, nfake=25, seed=0, snr_keep=5.0, target=None):
    P = prepare(files, nfake, seed, target)
    globals().update({})
    t0, D, W, w, t_hr, rates, step, sig, T, Tsd, static, bright, edge, hot = (P[k] for k in
        ['t0', 'D', 'W', 'w', 't_hr', 'rates', 'step', 'sig', 'T', 'Tsd', 'static', 'bright', 'edge', 'hot'])
    wref, J, ny, nx, tmid, fakes, meta, sd, span, ra0, de0, fwhm_b = (P[k] for k in ['wref', 'J', 'ny', 'nx', 'tmid', 'fakes', 'meta', 'sd', 'span', 'ra0', 'de0', 'fwhm_b'])
    g = gauss_psf(sig); g2 = (g**2).sum()
    best = np.full((ny, nx), -np.inf, np.float32); barg = np.zeros((ny, nx), np.int32)
    bflux = np.zeros((ny, nx), np.float32)
    print("nrates", len(rates), "span", round(span,2), flush=True)
    for j, v in enumerate(rates):
        S, Ws = shift_stack(D, W, t_hr, v, 0)
        num = ndimage.gaussian_filter(S, sig, mode='constant', truncate=3.0)  # sum_k w_k (g*D_k)
        den = g2*ndimage.gaussian_filter(Ws, sig/np.sqrt(2), mode='constant', truncate=3.0)  # sum_k w_k sum(g^2)
        with np.errstate(invalid='ignore', divide='ignore'):
            flux = num/np.maximum(den, 1e-12)
            snr = num/np.sqrt(np.maximum(den, 1e-12))
        snr = np.where(Ws > 0.3*w.sum(), snr, 0)
        upd = snr > best
        best[upd] = snr[upd]; barg[upd] = j; bflux[upd] = flux[upd]
    # empirical noise rescale using zero-rate-like statistic: robust std of best-map is biased; use a pure noise trial
    S0, W0 = shift_stack(D, W, t_hr, np.array([0., 0.]), 0)
    snr0 = ndimage.convolve(S0, g, mode='constant')/np.sqrt(np.maximum(ndimage.convolve(W0, g**2, mode='constant'), 1e-12))
    inner = (W0 > 0.5*w.sum()) & ~bright & ~edge
    # noise rescale from a fast-rate trial far outside the plausible cloud (no real movers, statics smeared)
    vfar = rates.mean(0)*-1.0
    Sf, Wf = shift_stack(D, W, t_hr, vfar, 0)
    snrf = ndimage.convolve(Sf, g, mode='constant')/np.sqrt(np.maximum(ndimage.convolve(Wf, g**2, mode='constant'), 1e-12))
    m = inner & (Wf > 0.5*w.sum())
    resc = 1.4826*np.nanmedian(np.abs(snrf[m] - np.nanmedian(snrf[m])))
    best /= resc; snr0 /= resc; snrf = snrf/resc
    stats_static_frac = float(static.mean())
    # flux: matched filter estimate num/den where den uses g^2 with weights -> flux = num/sum(w g^2) * (sum g^2 normalisation)
    np.savez_compressed(outprefix + '_maps.npz', best=best.astype(np.float16), barg=barg.astype(np.int16), snr0=snr0.astype(np.float16))
    # peaks
    mx = ndimage.maximum_filter(best, size=7)
    pk = (best == mx) & (best >= snr_keep) & inner
    ys, xs = np.nonzero(pk)
    rows = []
    for y, x in zip(ys, xs):
        v = rates[barg[y, x]]
        ra, dec = wref.all_pix2world(x*BIN+0.5, y*BIN+0.5, 0)
        f = bflux[y, x]
        rows.append(dict(x=x, y=y, ra=float(ra), dec=float(dec), mjd_mid=tmid, snr=float(best[y, x]), snr_static=float(snr0[y, x]), snr_far=float(snrf[y, x]),
                         vx=v[0], vy=v[1], vE_as_hr=float((J @ v)[0]), vN_as_hr=float((J @ v)[1]),
                         flux=float(f), mag=float(ZP - 2.5*np.log10(f)) if f > 0 else np.nan,
                         tmpl=float(T[y, x]/Tsd) if np.isfinite(T[y, x]) else np.nan))
    cand = pd.DataFrame(rows)
    # half-split test for candidates (cropped stacks around each peak)
    if len(cand):
        h1 = t_hr < np.median(t_hr); hs = []
        tmax = np.abs(t_hr).max()
        for r in cand.itertuples():
            if r.snr < 5.5:
                hs.append([np.nan, np.nan]); continue
            m = int(np.ceil(np.hypot(r.vx, r.vy)*tmax)) + 12
            y0, y1, x0, x1 = max(r.y-m, 0), min(r.y+m+1, ny), max(r.x-m, 0), min(r.x+m+1, nx)
            out = []
            for hm in (h1, ~h1):
                S, Ws = shift_stack(D[hm, y0:y1, x0:x1], W[hm, y0:y1, x0:x1], t_hr[hm], np.array([r.vx, r.vy]), 0)
                n = ndimage.gaussian_filter(S, sig, mode='constant', truncate=3.0)
                dn = g2*ndimage.gaussian_filter(Ws, sig/np.sqrt(2), mode='constant', truncate=3.0)
                out.append(float(n[r.y-y0, r.x-x0]/np.sqrt(max(dn[r.y-y0, r.x-x0], 1e-12))/resc))
            hs.append(out)
        cand['snr_h1'], cand['snr_h2'] = np.array(hs).T
    # fake recovery
    fk = pd.DataFrame(fakes).drop(columns=[])
    fk['rec'] = 0; fk['rec_snr'] = np.nan
    for i, f in fk.iterrows():
        if not inner[int(f.y0), int(f.x0)]:
            fk.loc[i, 'rec'] = -1; continue
        if len(cand):
            dd = np.hypot(cand.x - f.x0, cand.y - f.y0)
            dv = np.hypot(cand.vx - f.vx, cand.vy - f.vy)
            mm = (dd <= 2.5) & (dv <= 2.5*step)
            if mm.any():
                fk.loc[i, 'rec'] = 1; fk.loc[i, 'rec_snr'] = cand[mm].snr.max()
    if len(cand):
        isf = np.zeros(len(cand), bool)
        for f in fakes:
            isf |= (np.hypot(cand.x - f['x0'], cand.y - f['y0']) <= 4)
        cand['is_fake'] = isf
    # 5-sigma point-source depth of a single exposure and of the full stack
    lim1 = ZP - 2.5*np.log10(5*np.median(sd)*np.sqrt(4*np.pi*sig**2))
    limS = ZP - 2.5*np.log10(5/np.sqrt(w.sum())*np.sqrt(4*np.pi*sig**2)*resc)
    stats = dict(n=len(meta), span_hr=float(span), nrates=int(len(rates)), step_px_hr=float(step), fwhm_as=float(fwhm_b*BIN*0.263),
                 resc=float(resc), lim1=float(lim1), limS=float(limS), ra=float(ra0), dec=float(de0), mjd_mid=float(tmid),
                 secs=time.time()-t0, static_frac=stats_static_frac, hot_frac=float(hot.mean()), J=J.tolist())
    cand.to_csv(outprefix + '_cand.csv', index=False); fk.to_csv(outprefix + '_fakes.csv', index=False)
    json.dump(stats, open(outprefix + '_stats.json', 'w'))
    return cand, fk, stats


if __name__ == '__main__':
    import glob
    files = sorted(glob.glob(sys.argv[1]))
    c, f, s = run(files, sys.argv[2])
    print(s); print(c.sort_values('snr', ascending=False).head(15).to_string()); print(f.to_string())
