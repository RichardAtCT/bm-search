"""Per-sweep matched-filter counts on nside-512 (nest) HEALPix pixels.
For each filter variant (on-isochrone, off-isochrone controls) and distance modulus,
count PSF stars with 17 < g0 < G_FAINT, no BRIGHT/GALAXY/CLUSTER mask bits, inside the selection.
Writes data/maps/per_sweep/<sweep>.npz with sparse (pix, count) per key 'v{variant}_dm{dm}'."""
import sys, os, glob, numpy as np, pandas as pd, healpy as hp
sys.path.insert(0, os.path.dirname(__file__))
from iso import FastIso
NSIDE = 512; G_BRIGHT = 17.0; G_FAINT = 23.2
DMS = [16.0, 16.5, 17.0, 17.5, 18.0, 18.5]
VARIANTS = {"on": 0.0, "red1": +0.20, "red2": +0.35}
MASK = (1 << 1) | (1 << 12) | (1 << 13)
SEL = {k: FastIso(colour_shift=v) for k, v in VARIANTS.items()}
outdir = "/tmp/streams/data/maps/per_sweep"; os.makedirs(outdir, exist_ok=True)

def do(path):
    out = os.path.join(outdir, os.path.basename(path).replace(".parquet", ".npz"))
    if os.path.exists(out): return
    d = pd.read_parquet(path, columns=["ra", "dec", "g", "r", "gerr", "rerr", "maskbits"])
    d = d[((d.maskbits & MASK) == 0) & (d.g > G_BRIGHT) & (d.g < G_FAINT)]
    pix = hp.ang2pix(NSIDE, d.ra.values, d.dec.values, lonlat=True, nest=True)
    g = d.g.values.astype(float); gr = (d.g - d.r).values.astype(float)
    sgr = np.hypot(d.gerr.values, d.rerr.values).astype(float)
    res = {}
    up, inv = np.unique(pix, return_inverse=True)
    res["all_pix"] = up; res["all_n"] = np.bincount(inv).astype(np.int32)
    anyon = np.zeros(len(g), bool)
    for k, S in SEL.items():
        for dm in DMS:
            m = S.select(g, gr, sgr, dm)
            if k == "on": anyon |= m
            u, c = np.unique(pix[m], return_counts=True)
            res[f"{k}_{dm:.1f}_pix"] = u.astype(np.int32); res[f"{k}_{dm:.1f}_n"] = c.astype(np.int32)
    # systematics template: same magnitude range, fails every on-isochrone selection (DM 16-18.5)
    u, c = np.unique(pix[~anyon], return_counts=True)
    res["comp_pix"] = u.astype(np.int32); res["comp_n"] = c.astype(np.int32)
    np.savez_compressed(out + ".tmp.npz", **res); os.replace(out + ".tmp.npz", out)

if __name__ == "__main__":
    files = sys.argv[1:] or sorted(glob.glob("/tmp/streams/data/sweeps/*.parquet"))
    from multiprocessing import Pool
    with Pool(int(os.environ.get("NPROC", 1))) as p: p.map(do, files, chunksize=4)
