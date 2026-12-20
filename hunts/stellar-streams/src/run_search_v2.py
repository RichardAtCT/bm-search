"""v2 search runner. Usage: run_search_v2.py OUT.parquet REGION [variants] [dms]
MODE=w (default): weighted matched filter + weighted template (finder_v2.scan_w).
MODE=h: v1 hard-cut counts with the v1 template statistic (finder.scan, template=True) on the same v2 data (comparison).
Patches, regions and output columns as v1 (run_search.py)."""
import sys, os, numpy as np, healpy as hp, pandas as pd
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from finder import Patch, scan, endpoints, NSIDE
from finder_v2 import scan_w
from footprint import load, region_mask
OUT, REGION = sys.argv[1], sys.argv[2]
VARIANTS = sys.argv[3].split(",") if len(sys.argv) > 3 else ["on", "red1", "red2"]
DMS = [float(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else [16.0, 16.5, 17.0, 17.5, 18.0, 18.5]
MODE = os.environ.get("MODE", "w")
PARAMS = dict(widths=(0.25, 0.6), lengths=(8.0, 16.0), zmin=4.0)
PATCH_R = 18.0
F = load("/tmp/streams/data/maps/v2/maps_v2.npz")
reg = region_mask(REGION) & F["usable"]
ra_all, dec_all = hp.pix2ang(NSIDE, np.nonzero(reg)[0], nest=True, lonlat=True)
cnt = np.bincount(hp.ang2pix(4, ra_all, dec_all, lonlat=True), minlength=hp.nside2npix(4))
ctr = [(*hp.pix2ang(4, ip, lonlat=True), ip) for ip in np.nonzero(cnt > 200)[0]]
print(len(ctr), "patches", MODE, flush=True)

def work(args):
    ra0, dec0, ip, key = args
    P = Patch(ra0, dec0, PATCH_R); U = F["usable"][P.pix]; Uf = U.astype(float)
    if MODE == "w":
        seg = scan_w(P, F["W_" + key][P.pix]*Uf, F["W2_" + key][P.pix]*Uf, F["T_" + key][P.pix]*Uf, F["T2_" + key][P.pix]*Uf, U, **PARAMS)
    else:
        seg = scan(P, F["H_" + key][P.pix]*Uf, F["Hcomp"][P.pix]*Uf, U, template=True, **PARAMS)
    if len(seg) == 0: return None
    (ra1, d1), (ram, dm_), (ra2, d2) = endpoints(P, seg)
    df = pd.DataFrame(seg); df["ra1"], df["dec1"], df["ra_mid"], df["dec_mid"], df["ra2"], df["dec2"] = ra1, d1, ram, dm_, ra2, d2
    df["key"] = key; df["patch_ra"], df["patch_dec"] = ra0, dec0
    pm = hp.ang2pix(NSIDE, ram, dm_, lonlat=True, nest=True)
    return df[reg[pm] & (hp.ang2pix(4, ram, dm_, lonlat=True) == ip)]

if __name__ == "__main__":
    res = []
    with Pool(int(os.environ.get("NPROC", 4))) as pool:
        for k in VARIANTS:
            for dm in DMS:
                key = f"{k}_{dm:.1f}"
                for df in pool.imap_unordered(work, [(a, b, c, key) for a, b, c in ctr]):
                    if df is not None: res.append(df)
                print(key, "done", sum(len(x) for x in res), flush=True)
    out = pd.concat(res, ignore_index=True); out.to_parquet(OUT); print("segments", len(out))
