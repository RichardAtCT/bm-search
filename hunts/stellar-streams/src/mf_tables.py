"""Build the frozen matched-filter tables from the development region only (RA 300-30, Dec -65..-20, |b| > 30,
outside the LMC 20 deg / SMC 12 deg masks): background Hess B(g, g-r), the weight cap, and the template weights v_k,DM(g).
Output data/mf/B_v.npz. Run once; the tables are part of the method that gets frozen."""
import sys, os, glob, re, numpy as np, pandas as pd, healpy as hp
sys.path.insert(0, os.path.dirname(__file__))
import mf
from mf import Weights, gaia_keep, DMS, VARIANTS, GB0, DGB, NGB, C0, DC, NC, FLOOR_FRAC, W_CAP
from gaia_load import match
from build_maps_v2 import stars
from scipy.ndimage import gaussian_filter
from astropy.coordinates import SkyCoord; import astropy.units as u
dev = [f"/tmp/streams/data/sweeps/{s.replace('.fits', '.parquet')}" for s in open("/tmp/streams/config/sweeps_dev.txt").read().split()]
dev = [f for f in dev if os.path.exists(f)]
print(len(dev), "dev sweeps", flush=True)
def sel(d):
    ra, dec = d.ra.values, d.dec.values
    b = SkyCoord(ra*u.deg, dec*u.deg).galactic.b.deg
    ok = (np.abs(b) > 30) & (((ra >= 300) | (ra < 30)) & (dec >= -65) & (dec <= -20))
    for r0, d0, rad in [(80.894, -69.756, 20.0), (13.187, -72.829, 12.0)]:
        ok &= hp.rotator.angdist([r0, d0], [ra, dec], lonlat=True) > np.radians(rad)
    return d[ok].reset_index(drop=True)
D = pd.concat([sel(stars(f)) for f in dev], ignore_index=True)
print(len(D), "dev stars", flush=True)
g = D.g.values.astype(float); gr = (D.g - D.r).values.astype(float); s = np.hypot(D.gerr, D.rerr).values.astype(float)
H, _, _ = np.histogram2d(g, gr, bins=[GB0 + DGB*np.arange(NGB+1), C0 + DC*np.arange(NC+1)])
H = gaussian_filter(H, (1.0, 3.0))
gc = GB0 + DGB*(np.arange(NGB) + 0.5); cc = C0 + DC*(np.arange(NC) + 0.5)
reg = (gc[:, None] > 17) & (gc[:, None] < 23.5) & (cc[None, :] > -0.2) & (cc[None, :] < 1.2) & (H > 0)
B = np.maximum(H, FLOOR_FRAC*np.median(H[reg]))
Wt = Weights(need_B=False)
raw = Wt.raw("on", g, gr, s, 17.0, B=B)
cap = W_CAP*np.median(raw[raw > 0])
print("cap", cap, "frac capped", np.mean(raw[raw > 0] > cap), flush=True)
gm, missing = match(D.ra.values, D.dec.values, g)
print("missing gaia pixels:", missing, "matched", np.isfinite(gm["pmra"]).sum(), flush=True)
assert not missing
anyon = np.zeros(len(g), bool)
for dm in DMS: anyon |= Wt.sel["on"].select(g, gr, s, dm)
ib = np.clip(((g - GB0)/DGB).astype(int), 0, NGB - 1)
out = dict(B=B, cap=cap)
for dm in DMS:
    keep = gaia_keep(D.ra.values, D.dec.values, gm["parallax"], gm["parallax_error"], gm["pmra"], gm["pmra_error"], gm["pmdec"], gm["pmdec_error"], dm)
    print(f"DM {dm}: Gaia cleaning removes {np.sum(~keep)} of {np.sum(np.isfinite(gm['pmra']))} matched", flush=True)
    for k in VARIANTS:
        w = np.minimum(Wt.raw(k, g, gr, s, dm, B=B), cap) * keep
        sw = np.bincount(ib, weights=w, minlength=NGB); nt = np.bincount(ib, weights=(~anyon & keep).astype(float), minlength=NGB)
        out[f"v_{k}_{dm:.1f}"] = np.where(nt > 50, sw/np.maximum(nt, 1), 0.0)
np.savez(mf.TAB + "B_v.npz", **out); print("saved")
