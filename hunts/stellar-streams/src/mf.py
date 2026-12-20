"""Matched-filter (weighted CMD) star weights for the v2 deeper search.

For filter variant k (isochrone shifted by colour_shift) and distance modulus DM, a star with dereddened g, g-r and
colour error s = hypot(gerr, rerr) gets weight
    w = S_k(M_g = g - DM, g-r, s) / B(g, g-r)      inside the frozen hard window of v1 (iso.FastIso.select), else 0,
S_k = Hess density of an old metal-poor population (MIST v1.2 DECam [Fe/H] = -2, 12.6 Gyr, Kroupa IMF; same SSP as
the injections) convolved in colour with a Gaussian of sigma_eff = sqrt(0.02^2 + s^2), in magnitude with 0.05 mag;
B = observed Hess density of all clean PSF stars in the development region (|b| > 30), floored at FLOOR_FRAC of its
median over the window region so that empty CMD corners cannot give huge weights. w is then capped at W_CAP x the
median weight of stars inside the on-window at DM 17 (dev data). Weights are relative: Z is scale-free.

Template ("comp"): stars that fail every on-isochrone window (DM 16-18.5), as in v1, but each template star carries
weight v_k,DM(g) = sum of filter weights / number of template stars in its 0.1-mag bin (dev region), so the template
has the same magnitude profile as the filter and carries the same depth-dependent survey patterns."""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from iso import FastIso
from popsynth import load_full, kroupa_sample
G_BRIGHT, G_FAINT = 17.0, float(os.environ.get("G_FAINT", 23.5))
DMS = [16.0, 16.5, 17.0, 17.5, 18.0, 18.5]
VARIANTS = {"on": 0.0, "red1": +0.20, "red2": +0.35}
MASK = (1 << 1) | (1 << 12) | (1 << 13)
TAB = "/tmp/streams/data/mf/"
# grids
M0, DMB, NM = -4.0, 0.05, 260         # absolute g grid for S
C0, DC, NC = -0.8, 0.01, 260          # colour grid
SIG = np.array([0.01, 0.02, 0.03, 0.045, 0.06, 0.08, 0.10, 0.13, 0.16, 0.20, 0.25, 0.32])
GB0, DGB, NGB = 14.0, 0.1, 100        # apparent g grid for B and v
FLOOR_FRAC, W_CAP = 0.05, 20.0

def _gauss_conv_rows(H, sig_bins):
    x = np.arange(-60, 61) * 1.0
    k = np.exp(-0.5 * (x / max(sig_bins, 0.3))**2); k /= k.sum()
    from scipy.ndimage import convolve1d
    return convolve1d(H, k, axis=1, mode="constant")

def build_S(shift):
    d = load_full()
    m = d.initial_mass.values; G = d.DECam_g.values; R = d.DECam_r.values
    mm = np.linspace(m.min(), m.max(), 200000)
    rng = np.random.default_rng(1)
    # IMF weight per fine mass step (Kroupa, alpha 1.3 below 0.5, 2.3 above; continuous)
    phi = np.where(mm < 0.5, mm**-1.3, 0.5 * mm**-2.3)
    Gm, Rm = np.interp(mm, m, G), np.interp(mm, m, R); c = Gm - Rm + shift
    H, _, _ = np.histogram2d(Gm, c, bins=[M0 + DMB*np.arange(NM+1), C0 + DC*np.arange(NC+1)], weights=phi * np.gradient(mm))
    from scipy.ndimage import gaussian_filter1d
    H = gaussian_filter1d(H, 1.0, axis=0)  # 0.05 mag
    S = np.stack([_gauss_conv_rows(H, np.hypot(0.02, s) / DC) for s in SIG])
    return S / S.max()

class Weights:
    def __init__(self, need_B=True):
        self.sel = {k: FastIso(colour_shift=v) for k, v in VARIANTS.items()}
        f = TAB + "S.npz"
        if not os.path.exists(f):
            np.savez(f, **{k: build_S(v) for k, v in VARIANTS.items()})
        z = np.load(f); self.S = {k: z[k] for k in VARIANTS}
        if need_B:
            z = np.load(TAB + "B_v.npz"); self.B = z["B"]; self.cap = float(z["cap"])
            self.v = {k: z["v_" + k] for k in z.files if k.startswith("v_")}
    def raw(self, k, g, gr, s, dm, B=None):
        B = self.B if B is None else B
        iM = np.clip(np.round((g - dm - M0) / DMB - 0.5).astype(int), 0, NM - 1)
        ic = np.clip(np.round((gr - C0) / DC - 0.5).astype(int), 0, NC - 1)
        js = np.clip(np.searchsorted(SIG, s), 0, len(SIG) - 1)
        ib = np.clip(((g - GB0) / DGB).astype(int), 0, NGB - 1)
        w = self.S[k][js, iM, ic] / B[ib, ic]
        return np.where(self.sel[k].select(g, gr, s, dm), w, 0.0)
    def w(self, k, g, gr, s, dm):
        return np.minimum(self.raw(k, g, gr, s, dm), self.cap)
    def v_of(self, key, g):
        ib = np.clip(((g - GB0) / DGB).astype(int), 0, NGB - 1)
        return self.v[key][ib]

# ---- Gaia DR4 foreground cleaning (per DM) --------------------------------------------------------------------
VSUN = None
def reflex_pm(ra, dec, d_kpc):
    """Proper motion (mas/yr, pmra*, pmdec) of a star at rest in the Galactocentric frame at distance d (solar reflex),
    astropy Galactocentric defaults (v_sun = (12.9, 245.6, 7.78) km/s)."""
    global VSUN
    if VSUN is None:
        import astropy.coordinates as ac, astropy.units as u
        gc = ac.Galactocentric()
        vs = gc.galcen_v_sun.xyz.to(u.km/u.s).value            # (U, V+Vc, W) in Galactic cartesian axes (x to GC)
        R = ac.Galactic(l=[0, 90, 0]*u.deg, b=[0, 0, 90]*u.deg).transform_to(ac.ICRS()).cartesian.xyz.value  # columns: galactic x,y,z unit vectors in ICRS
        VSUN = R @ vs   # R[:, j] = Galactic axis j in ICRS
    a, dd = np.radians(ra), np.radians(dec)
    e = np.stack([-np.sin(a), np.cos(a), np.zeros_like(a)], 1)
    n = np.stack([-np.sin(dd)*np.cos(a), -np.sin(dd)*np.sin(a), np.cos(dd)], 1)
    k = 4.740470446 * d_kpc
    return -(e @ VSUN) / k, -(n @ VSUN) / k

VT_MAX, NSIG, PLX_FLOOR = 400.0, 3.0, 0.03
def gaia_keep(ra, dec, plx, plx_err, pmra, pmra_err, pmdec, pmdec_err, dm):
    """True for stars consistent with a distant halo star at DM: no Gaia match (NaN) or
    parallax - 1/d < 3 sigma + 0.03 mas and |pm - reflex(d)| < 400 km/s/(4.74 d) + 3 sigma_pm."""
    d = 10**(dm/5 - 2)
    has = np.isfinite(pmra) & np.isfinite(plx)
    keep = np.ones(len(ra), bool)
    if has.any():
        i = np.nonzero(has)[0]
        rpa, rpd = reflex_pm(ra[i], dec[i], d)
        sp = np.maximum(pmra_err[i], pmdec_err[i])
        dpm = np.hypot(pmra[i] - rpa, pmdec[i] - rpd)
        bad = (plx[i] - 1/d > NSIG*plx_err[i] + PLX_FLOOR) | (dpm > VT_MAX/(4.740470446*d) + NSIG*sp)
        keep[i[bad]] = False
    return keep
