"""Isochrone matched-filter overdensity search on a tangent-plane grid (simple-style).
For each distance modulus: select isochrone-consistent stars, count them in a top-hat
aperture of radius r_ap at every grid cell, compare to the local background (annulus
density, coverage-corrected) and convert the Poisson tail probability to a Gaussian sigma.
"""
import numpy as np
from scipy import ndimage, stats, signal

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

def disk(rpix):
    r = int(np.ceil(rpix)); yy, xx = np.mgrid[-r:r+1, -r:r+1]
    return (xx**2 + yy**2 <= rpix**2).astype(float)

def ring(r1, r2):
    r = int(np.ceil(r2)); yy, xx = np.mgrid[-r:r+1, -r:r+1]; rr = np.hypot(xx, yy)
    return ((rr >= r1) & (rr <= r2)).astype(float)

def poisson_sigma(n, lam):
    """Gaussian-equivalent significance of observing >= n given mean lam (one-sided)."""
    p = stats.poisson.sf(n - 1, lam)
    p = np.clip(p, 1e-300, 1)
    return stats.norm.isf(p)

class Grid:
    def __init__(self, ra0, dec0, half_deg, pix_deg=0.01):
        self.ra0, self.dec0, self.pix = ra0, dec0, pix_deg
        self.n = int(np.ceil(2*half_deg/pix_deg)); self.half = self.n*pix_deg/2
    def hist(self, x, y):
        H, _, _ = np.histogram2d(y, x, bins=self.n, range=[[-self.half, self.half]]*2)
        return H  # [iy, ix]
    def cell_xy(self, iy, ix):
        return -self.half + (ix+0.5)*self.pix, -self.half + (iy+0.5)*self.pix

def coverage_map(grid, x_all, y_all, cell_deg=1/30.):
    """Fraction-of-sky-covered map on the fine grid: a coarse cell (default 2') counts as
    covered if it holds >=1 catalogue source (any colour). Returns float map on fine grid."""
    f = int(round(cell_deg/grid.pix)); nc = grid.n//f
    H, _, _ = np.histogram2d(y_all, x_all, bins=nc, range=[[-grid.half, -grid.half+nc*f*grid.pix]]*2)
    cov = (H > 0).astype(float)
    full = np.kron(cov, np.ones((f, f)))
    out = np.zeros((grid.n, grid.n)); out[:full.shape[0], :full.shape[1]] = full
    return out

def conv(A, K):
    return np.clip(signal.fftconvolve(A, K, mode="same"), 0, None)

def significance_map(H, cov, r_ap_pix, r_in_pix, r_out_pix, floor=3.0):
    """Poisson significance of the aperture count vs annulus background. Cells whose
    Gaussian-approx significance is < floor are returned with that approximation."""
    K = disk(r_ap_pix); R = ring(r_in_pix, r_out_pix)
    n = np.round(conv(H, K)); a = conv(cov, K)
    nb = conv(H, R); ab = conv(cov, R)
    with np.errstate(invalid="ignore", divide="ignore"):
        lam = nb/ab * a
        z = (n - lam)/np.sqrt(lam)
    ok = (a > 0.6*K.sum()) & (ab > 0.5*R.sum()) & (nb > 0) & (lam > 0)
    sig = np.where(ok, z, np.nan)
    hi = ok & (z > floor)
    sig[hi] = poisson_sigma(n[hi].astype(int), lam[hi])
    return sig, n, lam
