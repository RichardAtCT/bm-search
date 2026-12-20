"""Run the segment finder over patches for given filter variants and distance moduli.
Usage: run_search.py OUT.parquet REGION [variants] [dms]
REGION: 'dev' (RA 300-30, Dec -65..-20), 'heldout' (everything else), or 'all'.
Patch centres: nside-4 pixel centres (ring order) whose 20-deg disc touches the region's usable footprint.
Segments are kept only if their midpoint lies in the region and in the usable footprint."""
import sys, os, numpy as np, healpy as hp, pandas as pd
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from finder import Patch, scan, endpoints, background, NSIDE
from footprint import load, region_mask
OUT, REGION = sys.argv[1], sys.argv[2]
VARIANTS = sys.argv[3].split(",") if len(sys.argv) > 3 else ["on", "red1", "red2"]
DMS = [float(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else [16.0, 16.5, 17.0, 17.5, 18.0, 18.5]
PARAMS = dict(widths=(0.25, 0.6), lengths=(8.0, 16.0), zmin=4.0)
PATCH_R = 18.0
BG_SIGMA = float(os.environ.get("BG_SIGMA", 3.0))
TEMPLATE = os.environ.get("TEMPLATE", "")   # e.g. 'comp': use that counted map as the expectation

F = load()  # dict with cov, usable, maps
reg = region_mask(REGION) & F["usable"]
SYS = {k: F[k] for k in ["depth_g", "depth_r", "ebv", "psf_g", "psf_r"] if k in F}
print("systematics maps:", list(SYS), flush=True)
# one patch per nside-4 (ring) pixel that holds usable region pixels; a segment belongs to the patch
# whose nside-4 pixel contains its midpoint (no duplicates between patches)
ctr = []
ra_all, dec_all = hp.pix2ang(NSIDE, np.nonzero(reg)[0], nest=True, lonlat=True)
p4_all = hp.ang2pix(4, ra_all, dec_all, lonlat=True)
cnt = np.bincount(p4_all, minlength=hp.nside2npix(4))
for ip in np.nonzero(cnt > 200)[0]:
    ra0, dec0 = hp.pix2ang(4, ip, lonlat=True); ctr.append((ra0, dec0, ip))
print(len(ctr), "patches", flush=True)

EMAP = {}
def work(args):
    ra0, dec0, ip, key = args
    P = Patch(ra0, dec0, PATCH_R)
    N = F["n_" + key][P.pix].astype(float); U = F["usable"][P.pix]
    if TEMPLATE:
        E = F["n_" + TEMPLATE][P.pix].astype(float) * U
    else:
        E = EMAP[key][P.pix] * F["cov"][P.pix] * U
    N = N * U
    seg = scan(P, N, E, U, template=bool(TEMPLATE), **PARAMS)
    if len(seg) == 0: return None
    (ra1, d1), (ram, dm_), (ra2, d2) = endpoints(P, seg)
    df = pd.DataFrame(seg); df["ra1"], df["dec1"], df["ra_mid"], df["dec_mid"], df["ra2"], df["dec2"] = ra1, d1, ram, dm_, ra2, d2
    df["key"] = key; df["patch_ra"], df["patch_dec"] = ra0, dec0
    pm = hp.ang2pix(NSIDE, ram, dm_, lonlat=True, nest=True)
    df = df[reg[pm] & (hp.ang2pix(4, ram, dm_, lonlat=True) == ip)]
    # keep segments whose midpoint is closest to this patch centre (dedupe overlapping patches)
    return df

if __name__ == "__main__":
    res = []
    for k in VARIANTS:
        for dm in DMS:
            key = f"{k}_{dm:.1f}"
            EMAP.clear()
            if not TEMPLATE: EMAP[key] = background(F["n_" + key], F["cov"], F["usable"], BG_SIGMA, sys=SYS)
            with Pool(4) as pool:
                for df in pool.imap_unordered(work, [(a, b, c, key) for a, b, c in ctr]):
                    if df is not None: res.append(df)
            print(key, "done", sum(len(x) for x in res), flush=True)
    out = pd.concat(res, ignore_index=True)
    out.to_parquet(OUT); print("segments", len(out))
