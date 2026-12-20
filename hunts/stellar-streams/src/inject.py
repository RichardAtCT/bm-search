"""Synthetic stream injection into the matched-filter count maps.
mu_V is the mean V surface brightness inside the FWHM band (76% of the light of a Gaussian profile):
total flux = 10^(-0.4 mu_V) * (L * 2.355 sigma) [arcsec^2] / 0.761."""
import numpy as np, healpy as hp
from popsynth import SSP
from build_maps import SEL, DMS, G_BRIGHT, G_FAINT
NSIDE = 512

def gc_frame(ra1, dec1, ra2, dec2):
    a = hp.ang2vec(ra1, dec1, lonlat=True); b = hp.ang2vec(ra2, dec2, lonlat=True)
    pole = np.cross(a, b); pole /= np.linalg.norm(pole)
    x = a; y = np.cross(pole, x)
    L = np.degrees(np.arccos(np.clip(np.dot(a, b), -1, 1)))
    return x, y, pole, L

def positions(ra1, dec1, ra2, dec2, sigma, n, rng):
    x, y, z, L = gc_frame(ra1, dec1, ra2, dec2)
    phi1 = np.radians(rng.uniform(0, L, n)); phi2 = np.radians(rng.normal(0, sigma, n))
    v = (np.cos(phi2)[:, None]*(np.cos(phi1)[:, None]*x + np.sin(phi1)[:, None]*y) + np.sin(phi2)[:, None]*z)
    ra, dec = hp.vec2ang(v, lonlat=True)
    return ra, dec, L

_ssp = None
def stream_stars(ra1, dec1, ra2, dec2, sigma, dm, muV, depth_g, depth_r, rng):
    """Return ra, dec, g, r, gerr, rerr of detected (S/N>3 in g and r) injected stars.
    depth_g/depth_r: nside-512 maps of 5-sigma PSF depth (mag)."""
    global _ssp
    if _ssp is None: _ssp = SSP()
    _, _, _, L = gc_frame(ra1, dec1, ra2, dec2)
    area = L*3600 * 2.355*sigma*3600
    Vtot = -2.5*np.log10(10**(-0.4*muV) * area / 0.761)
    n = _ssp.n_stars_for_MV(Vtot - dm, rng)
    G, R = _ssp.draw(n, rng)
    keep = (G + dm < G_FAINT + 1.0)   # fainter stars never enter the selection
    G, R = G[keep], R[keep]
    ra, dec, _ = positions(ra1, dec1, ra2, dec2, sigma, len(G), rng)
    p = hp.ang2pix(NSIDE, ra, dec, lonlat=True, nest=True)
    dg, dr = depth_g[p], depth_r[p]
    g0, r0 = G + dm, R + dm
    sng = 5*10**(-0.4*(g0 - dg)); snr = 5*10**(-0.4*(r0 - dr))
    gerr, rerr = 1.0857/sng, 1.0857/snr
    g = g0 + rng.normal(0, 1, len(g0))*gerr; r = r0 + rng.normal(0, 1, len(r0))*rerr
    ok = (sng > 3) & (snr > 3) & (dg > 0)
    return ra[ok], dec[ok], g[ok], r[ok], gerr[ok], rerr[ok], n

def injected_counts(ra, dec, g, r, gerr, rerr, variants=("on", "red1", "red2"), dms=DMS):
    """Sparse per-pixel counts of injected stars passing each filter: {key: (pix, n)}."""
    p = hp.ang2pix(NSIDE, ra, dec, lonlat=True, nest=True)
    m0 = (g > G_BRIGHT) & (g < G_FAINT)
    gr = g - r; s = np.hypot(gerr, rerr); out = {}; anyon = np.zeros(len(g), bool)
    for k in variants:
        for dm in dms:
            m = m0 & SEL[k].select(g, gr, s, dm)
            if k == "on": anyon |= m
            u, c = np.unique(p[m], return_counts=True)
            out[f"{k}_{dm:.1f}"] = (u, c)
    u, c = np.unique(p[m0 & ~anyon], return_counts=True); out["comp"] = (u, c)
    return out
