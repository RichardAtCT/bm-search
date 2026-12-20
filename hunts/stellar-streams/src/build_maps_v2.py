"""Per-sweep weighted matched-filter maps for the v2 deeper search (nside 512, nest).
For each variant k and DM: W = sum of matched-filter weights (mf.Weights.w) of stars kept by the Gaia DR4 cleaning at
that DM (mf.gaia_keep), W2 = sum of squared weights; T, T2 = the same for template stars (fail every on-isochrone window)
with weight v_k,DM(g). Also the v1 hard-cut counts (H_<key>, Hcomp: no weights, no Gaia cleaning) for comparison.
Clean PSF stars: no BRIGHT/GALAXY/CLUSTER mask bit, G_BRIGHT < g0 < G_FAINT.
Writes data/maps/v2/per_sweep/<sweep>.npz (sparse) and records sweeps whose Gaia pixels were missing."""
import sys, os, glob, numpy as np, pandas as pd, healpy as hp
sys.path.insert(0, os.path.dirname(__file__))
from mf import Weights, gaia_keep, DMS, VARIANTS, MASK, G_BRIGHT, G_FAINT
from gaia_load import match
NSIDE = 512
outdir = os.environ.get("OUTDIR", "/tmp/streams/data/maps/v2/per_sweep"); os.makedirs(outdir, exist_ok=True)
W = None

def stars(path):
    d = pd.read_parquet(path, columns=["ra", "dec", "g", "r", "gerr", "rerr", "maskbits"])
    return d[((d.maskbits & MASK) == 0) & (d.g > G_BRIGHT) & (d.g < G_FAINT)].reset_index(drop=True)

def do(path):
    global W
    if W is None: W = Weights()
    out = os.path.join(outdir, os.path.basename(path).replace(".parquet", ".npz"))
    if os.path.exists(out): return None
    d = stars(path)
    gm, missing = match(d.ra.values, d.dec.values, d.g.values)
    if missing and not os.environ.get("ALLOW_MISSING_GAIA"): return ("missing_gaia", path, missing)
    pix = hp.ang2pix(NSIDE, d.ra.values, d.dec.values, lonlat=True, nest=True)
    up, inv = np.unique(pix, return_inverse=True)
    S = lambda x: np.bincount(inv, weights=x, minlength=len(up)).astype(np.float32)
    g = d.g.values.astype(float); gr = (d.g - d.r).values.astype(float); s = np.hypot(d.gerr.values, d.rerr.values).astype(float)
    res = {"pix": up.astype(np.int32), "all": S(np.ones(len(g)))}
    anyon = np.zeros(len(g), bool)
    for dm in DMS: anyon |= W.sel["on"].select(g, gr, s, dm)
    res["Hcomp"] = S((~anyon).astype(float))
    for dm in DMS:
        keep = gaia_keep(d.ra.values, d.dec.values, gm["parallax"], gm["parallax_error"], gm["pmra"], gm["pmra_error"],
                         gm["pmdec"], gm["pmdec_error"], dm).astype(float)
        for k in VARIANTS:
            key = f"{k}_{dm:.1f}"
            w = W.w(k, g, gr, s, dm) * keep
            res["H_" + key] = S((W.sel[k].select(g, gr, s, dm)).astype(float))
            res["W_" + key] = S(w); res["W2_" + key] = S(w*w)
            t = np.where(anyon, 0.0, W.v_of(key, g)) * keep
            res["T_" + key] = S(t); res["T2_" + key] = S(t*t)
    res["n_gaia_matched"] = np.array([np.isfinite(gm["pmra"]).sum()])
    np.savez_compressed(out + ".tmp.npz", **res); os.replace(out + ".tmp.npz", out)
    return None

if __name__ == "__main__":
    files = sys.argv[1:] or sorted(glob.glob("/tmp/streams/data/sweeps/*.parquet"))
    from multiprocessing import Pool
    with Pool(int(os.environ.get("NPROC", 2))) as p:
        for r in p.imap_unordered(do, files, chunksize=1):
            if r: print(*r, flush=True)
