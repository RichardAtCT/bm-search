"""Linear-overdensity (stream segment) finder on matched-filter HEALPix maps (nside 512, nest).

Each patch is a disc of radius R around (ra0, dec0); its HEALPix pixels are placed on the gnomonic
tangent plane. For each trial angle theta the pixel centres are rotated to (u, v) = (cross-track,
along-track) and binned (sums of N, E and pixel counts) on a CELL-deg grid. For a strip of full width
w and length L:

  side bands: two bands of width w each, separated from the strip by a gap of w/2
  r   = N_side / E_side                    (local renormalisation)
  mu  = r * E_on
  Z   = (N_on - mu) / sqrt(mu + (E_on/E_side)^2 N_side)

E = coverage x background density (background(): Gaussian-smoothed density on the sphere).
Strips need >= 70% of their pixels usable, side bands >= 60%.
"""
import numpy as np, healpy as hp
from scipy import ndimage
NSIDE = 512
CELL = 0.1

def _smooth(m, sigma_deg):
    return hp.reorder(hp.smoothing(hp.reorder(m, n2r=True), sigma=np.radians(sigma_deg), iter=0, use_pixel_weights=False), r2n=True)

def background(nmap, cov, usable, sigma_deg=3.0, sys=None, nbins=20, iters=2, return_w=False):
    """Expected density per unit coverage. Large-scale part: Gaussian-smoothed density (sigma_deg).
    If sys (dict name -> map) is given, a multiplicative weight w(sys) is fitted by iterative 1-D binning
    (equal-population bins, ratio sum N / sum model) and the smoothing is redone on N/w."""
    u = usable & (cov > 0)
    w = np.ones_like(cov, dtype=float)
    def dens(wt):
        a = _smooth(np.where(u, nmap / np.maximum(cov*wt, 1e-3), 0.0) * cov * u, sigma_deg)
        b = _smooth(cov * u, sigma_deg)
        with np.errstate(all="ignore"): return np.clip(np.where(b > 0.05, a / b, 0.0), 0, None)
    d = dens(w)
    if sys:
        for _ in range(iters):
            for name, m in sys.items():
                model = cov * d * w
                x = m[u]; qs = np.unique(np.quantile(x, np.linspace(0, 1, nbins + 1)))
                ib = np.clip(np.searchsorted(qs, m, side="right") - 1, 0, len(qs) - 2)
                sn = np.bincount(ib[u], weights=nmap[u], minlength=len(qs)-1)
                sm = np.bincount(ib[u], weights=model[u], minlength=len(qs)-1)
                f = np.where(sm > 0, sn / np.maximum(sm, 1e-9), 1.0)
                w = w * f[ib]
            d = dens(w)
    return (d * w, w) if return_w else d * w
def tangent(ra, dec, ra0, dec0):
    ra, dec, ra0, dec0 = map(np.radians, (ra, dec, ra0, dec0))
    cosc = np.sin(dec0)*np.sin(dec) + np.cos(dec0)*np.cos(dec)*np.cos(ra-ra0)
    x = np.cos(dec)*np.sin(ra-ra0)/cosc
    y = (np.cos(dec0)*np.sin(dec) - np.sin(dec0)*np.cos(dec)*np.cos(ra-ra0))/cosc
    return np.degrees(x), np.degrees(y)

def untangent(x, y, ra0, dec0):
    x, y = np.radians(x), np.radians(y); ra0, dec0 = np.radians(ra0), np.radians(dec0)
    rho = np.hypot(x, y); c = np.arctan(rho)
    with np.errstate(invalid="ignore", divide="ignore"):
        dec = np.arcsin(np.cos(c)*np.sin(dec0) + np.where(rho > 0, y*np.sin(c)*np.cos(dec0)/rho, 0))
    ra = ra0 + np.arctan2(x*np.sin(c), rho*np.cos(dec0)*np.cos(c) - y*np.sin(dec0)*np.sin(c))
    return np.degrees(ra) % 360, np.degrees(dec)

class Patch:
    def __init__(self, ra0, dec0, radius=20.0):
        self.ra0, self.dec0, self.R = ra0, dec0, radius
        v = hp.ang2vec(ra0, dec0, lonlat=True)
        self.pix = hp.query_disc(NSIDE, v, np.radians(radius), nest=True)
        ra, dec = hp.pix2ang(NSIDE, self.pix, nest=True, lonlat=True)
        self.x, self.y = tangent(ra, dec, ra0, dec0)
        self.nb = int(np.ceil(2*np.tan(np.radians(radius))*57.2958/CELL)) + 2
        self.h = self.nb*CELL/2

def boxsum(a, n, axis):
    c = np.cumsum(np.pad(a, [(1, 0) if i == axis else (0, 0) for i in range(a.ndim)]), axis=axis)
    L = a.shape[axis]; lo = np.clip(np.arange(L) - n//2, 0, L); hi = np.clip(np.arange(L) - n//2 + n, 0, L)
    return np.take(c, hi, axis=axis) - np.take(c, lo, axis=axis)

def scan(patch, N, E, U, widths=(0.25, 0.6), lengths=(8.0, 16.0), angles=None, zmin=3.5, keep_maps=False, template=False):
    """N, E, U: per-pixel arrays for patch.pix (counts, expectation, usable flag 0/1).
    Returns array of segments: theta, u, v, w, L, Z, N_on, mu (u = cross-track, v = along-track centre)."""
    if angles is None: angles = np.arange(0, 180, 2.0)
    nb, h = patch.nb, patch.h
    out = []; zmaps = {}
    allp = np.ones_like(N)
    for th in angles:
        t = np.radians(th)
        u = patch.x*np.cos(t) + patch.y*np.sin(t); v = -patch.x*np.sin(t) + patch.y*np.cos(t)
        iu = np.floor((u + h)/CELL).astype(int); iv = np.floor((v + h)/CELL).astype(int)
        idx = iv*nb + iu
        G = lambda w: np.bincount(idx, weights=w, minlength=nb*nb).reshape(nb, nb)  # [iv, iu]
        gN, gE, gU, gA = G(N), G(E), G(U.astype(float)), G(allp)
        for w in widths:
            nw = max(1, int(round(w/CELL))); gap = max(1, nw//2); off = nw + gap
            xs = lambda A: boxsum(A, nw, 1)
            Non, Eon, Uon, Aon = xs(gN), xs(gE), xs(gU), xs(gA)
            sd = lambda A: np.roll(A, off, 1) + np.roll(A, -off, 1)
            Nsd, Esd, Usd, Asd = sd(Non), sd(Eon), sd(Uon), sd(Aon)
            for L in lengths:
                nl = int(round(L/CELL)); ys = lambda A: boxsum(A, nl, 0)
                a_on, e_on, u_on, p_on = ys(Non), ys(Eon), ys(Uon), ys(Aon)
                a_sd, e_sd, u_sd, p_sd = ys(Nsd), ys(Esd), ys(Usd), ys(Asd)
                expect_on = nw*nl*CELL**2/hp.nside2pixarea(NSIDE, degrees=True)
                ok = (u_on >= 0.7*expect_on) & (u_sd >= 0.6*2*expect_on) & (e_sd > 0) & (e_on > 0)
                with np.errstate(all="ignore"):
                    r_ = a_sd/e_sd; mu = r_*e_on
                    if template:   # E is a counted template (Poisson itself): var(N_on - r C_on)
                        var = mu + r_*mu + (e_on/e_sd)**2*a_sd + (r_*e_on/e_sd)**2*e_sd
                    else:
                        var = mu + (e_on/e_sd)**2*a_sd
                    Z = np.where(ok, (a_on - mu)/np.sqrt(var), -99.0)
                Z[:, :off] = -99; Z[:, -off:] = -99
                mx = ndimage.maximum_filter(Z, size=(max(3, nl//2), max(3, 2*nw)))
                jv, iu_ = np.nonzero((Z >= zmin) & (Z == mx))
                if len(jv):
                    # along-track uniformity: excess in each quarter of the strip (same local ratio r_)
                    nq = max(1, nl//4); qa, qe = boxsum(Non, nq, 0), boxsum(Eon, nq, 0)
                    offs = [-(3*nl)//8, -nl//8, nl//8, (3*nl)//8]
                for j, i in zip(jv, iu_):
                    exc = []; zq = []
                    for o in offs:
                        jj = min(max(j + o, 0), nb - 1)
                        m_ = r_[j, i]*qe[jj, i]; ex = qa[jj, i] - m_
                        exc.append(ex); zq.append(ex/np.sqrt(max(m_*(1 + (r_[j, i] if template else 0)), 1e-9)))
                    tot = a_on[j, i] - mu[j, i]
                    out.append((th, -h + (i+0.5)*CELL, -h + (j+0.5)*CELL, w, L, Z[j, i], a_on[j, i], mu[j, i],
                                int(np.sum(np.array(zq) >= 1.0)), float(max(exc)/tot) if tot > 0 else 9.0, float(min(zq))))
                if keep_maps: zmaps[(th, w, L)] = Z
    out = np.array(out, dtype=[("theta", "f4"), ("u", "f4"), ("v", "f4"), ("w", "f4"), ("L", "f4"),
                               ("Z", "f4"), ("n_on", "f4"), ("mu", "f4"), ("nq_pos", "i2"), ("fmax_q", "f4"), ("zq_min", "f4")])
    return (out, zmaps) if keep_maps else out

def endpoints(patch, seg):
    """Sky endpoints and midpoint of segments (arrays)."""
    t = np.radians(seg["theta"]); res = []
    for dv in (-seg["L"]/2, 0*seg["L"], seg["L"]/2):
        u, v = seg["u"], seg["v"] + dv
        x = u*np.cos(t) - v*np.sin(t); y = u*np.sin(t) + v*np.cos(t)
        res.append(untangent(x, y, patch.ra0, patch.dec0))
    return res  # [(ra1,dec1), (ram,decm), (ra2,dec2)]

def background_template(nmap, tmap, cov, usable, sigma_deg=3.0, sigma_t=0.5):
    """Expected density per unit coverage from a systematics template.
    T = template density (stars that fail every on-isochrone selection) smoothed with sigma_t;
    E/cov = T * S(N) / S(cov*T), S = Gaussian smoothing with sigma_deg over usable pixels.
    Small-scale survey patterns shared by all PSF-classified sources (depth, seeing, star-galaxy
    leakage, tiling) are carried by T; the ratio of filter to template varies only on sigma_deg scales."""
    u = (usable & (cov > 0)).astype(float)
    a = _smooth(tmap * u, sigma_t); b = _smooth(cov * u, sigma_t)
    with np.errstate(all="ignore"): T = np.where(b > 0.05, a / b, 0.0)
    num = _smooth(nmap * u, sigma_deg); den = _smooth(cov * T * u, sigma_deg)
    with np.errstate(all="ignore"): R = np.where(den > 0, num / den, 0.0)
    return np.clip(R * T, 0, None)
