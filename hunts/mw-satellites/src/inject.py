"""Fake-satellite injection: sample an old metal-poor population (MIST [Fe/H]=-2, Kroupa-like IMF
via isochrone initial_mass), Plummer profile, photometric noise from the local snr-mag relation,
inject into real DR11 stars around a random position, and measure the matched-filter significance
at the injected position (best over the DM/aperture grid within 3')."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from iso import load_iso, FastIso
from mfilter import tangent, Grid, coverage_map, significance_map
ISO = load_iso(); F = FastIso()
def sample_pop(Mv_target, rng):
    d = ISO[ISO.phase.isin([0, 2, 3])].sort_values("initial_mass")
    m = d.initial_mass.values; g = d.DECam_g.values; r = d.DECam_r.values
    # Kroupa IMF dN/dm ~ m^-2.3 above 0.5, m^-1.3 below; sample down to 0.1 Msun (fainter stars undetected anyway)
    mmax = m.max()
    def draw(n):
        u = rng.uniform(size=n); a = -1.3
        lo, hi = 0.1, mmax
        x = (lo**(1-2.3) + u*(hi**(1-2.3) - lo**(1-2.3)))**(1/(1-2.3))
        return x
    # V from g,r (Jester-like for AB DECam approx: V = g - 0.59(g-r) - 0.01)
    stars_g, stars_r = [], []; L = 0.0
    Ltarget = 10**(-0.4*Mv_target)
    while L < Ltarget:
        x = draw(2000); x = x[x <= mmax]
        gg = np.interp(x, m, g); rr = np.interp(x, m, r)
        V = gg - 0.59*(gg - rr) - 0.01
        c = np.cumsum(10**(-0.4*V)); k = np.searchsorted(c, Ltarget - L)
        stars_g.append(gg[:k+1]); stars_r.append(rr[:k+1]); L += c[min(k, len(c)-1)]
    return np.concatenate(stars_g), np.concatenate(stars_r)
def snr_model(mag, snr):
    ok = np.isfinite(mag) & (snr > 3)
    b = np.linspace(16, 24.5, 35); i = np.digitize(mag[ok], b)
    med = np.array([np.median(snr[ok][i == j]) if (i == j).sum() > 10 else np.nan for j in range(1, len(b))])
    c = 0.5*(b[1:] + b[:-1]); k = np.isfinite(med)
    return lambda x: np.exp(np.interp(x, c[k], np.log(med[k])))
def inject_and_measure(stars, ra0, dec0, dm, Mv, rh_pc, rng, glim=23.5, aps=(1.5, 3.0, 6.0, 12.0)):
    g_abs, r_abs = sample_pop(Mv, rng)
    g = g_abs + dm; r = r_abs + dm
    sg_m = snr_model(stars.g.values, stars.snr_g.values); sr_m = snr_model(stars.r.values, stars.snr_r.values)
    sng, snr_ = sg_m(g), sr_m(r)
    g = g + rng.normal(size=len(g))*1.0857/sng; r = r + rng.normal(size=len(r))*1.0857/snr_
    det = (sng > 3) & (snr_ > 3) & (g < 24.2)
    # simple completeness roll-off near the limit
    det &= rng.uniform(size=len(g)) < 1/(1 + np.exp((g - 24.3)/0.2))
    D_pc = 10**((dm + 5)/5); a_deg = np.degrees(rh_pc/D_pc)
    n = det.sum(); u = rng.uniform(size=n); rr = a_deg/np.sqrt(u**(-2/3) - 1); th = rng.uniform(0, 2*np.pi, n)
    rr = np.minimum(rr, 10*a_deg)
    fake = pd.DataFrame(dict(x=rr*np.cos(th), y=rr*np.sin(th), g=g[det], r=r[det], snr_g=sng[det], snr_r=snr_[det]))
    x, y = tangent(stars.ra.values, stars.dec.values, ra0, dec0)
    X = np.r_[x, fake.x]; Y = np.r_[y, fake.y]; G_ = np.r_[stars.g.values, fake.g]; R_ = np.r_[stars.r.values, fake.r]
    SG = np.r_[stars.snr_g.values, fake.snr_g]; SR = np.r_[stars.snr_r.values, fake.snr_r]
    grid = Grid(ra0, dec0, 1.5, 0.01); cov = coverage_map(grid, X, Y)
    sgr = 1.0857*np.hypot(1/SG, 1/SR); best = 0; arg = None
    c = grid.n//2
    for dmt in np.arange(16.0, 23.01, 0.5):
        if abs(dmt - dm) > 1.01: continue
        m = (G_ < glim) & (G_ > 16) & F.select(G_, G_ - R_, sgr, dmt)
        H = grid.hist(X[m], Y[m])
        for ap in aps:
            rap = ap/60/grid.pix; rin = max(15.0, 3*ap)/60/grid.pix
            s, nn, lam = significance_map(H, cov, rap, rin, 2*rin)
            w = int(3/60/grid.pix); v = np.nanmax(s[c-w:c+w+1, c-w:c+w+1])
            if v > best: best, arg = v, (dmt, ap)
    return best, arg, int(det.sum()), int((fake.g < glim).sum())
