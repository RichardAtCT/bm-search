"""Combine per-sweep sparse counts into full nside-512 maps and build the footprint/coverage.
Output data/maps/maps_n512.npz: counts[key] float32 arrays, cov (fraction of pixel usable),
depth_g, depth_r, ebv (mean over usable randoms), and the search mask."""
import glob, sys, numpy as np, healpy as hp
NSIDE = 512; NPIX = hp.nside2npix(NSIDE)
files = sorted(glob.glob("/tmp/streams/data/maps/per_sweep/*.npz"))
maps = {}
for f in files:
    z = np.load(f)
    for k in z.files:
        if k.endswith("_pix"):
            key = k[:-4]
            if key not in maps: maps[key] = np.zeros(NPIX, np.float32)
            np.add.at(maps[key], z[k], z[key + "_n"])
rnd = [np.load(f) for f in sorted(glob.glob("/tmp/streams/data/raw/randoms_*_n512.npz"))]
n_ok = sum(r["n_ok"] for r in rnd); n_all = sum(r["n_all"] for r in rnd)
dens = 2500.0 * len(rnd) * hp.nside2pixarea(NSIDE, degrees=True)
with np.errstate(all="ignore"):
    cov = np.clip(n_ok / dens, 0, 1.0)
    dg = sum(r["dg"] for r in rnd) / n_ok; dr = sum(r["dr"] for r in rnd) / n_ok
    ebv = sum(r["ebv"] for r in rnd) / n_ok
    rs = [r for r in rnd if "sg" in r.files]
    psf = {}
    if rs:
        nn = sum(r["n_ok"] for r in rs)
        psf = {"psf_g": np.nan_to_num(sum(r["sg"] for r in rs) / nn).astype(np.float32),
               "psf_r": np.nan_to_num(sum(r["sr"] for r in rs) / nn).astype(np.float32)}
done = np.zeros(NPIX, bool)  # pixels whose sweeps are reduced
th, ph = hp.pix2ang(NSIDE, np.arange(NPIX), nest=True, lonlat=True)
import re
for f in files:
    m = re.search(r"sweep-(\d{3})([mp])(\d{3})-(\d{3})([mp])(\d{3})", f)
    ra0, ra1 = int(m[1]), int(m[4]); d0 = int(m[3])*(-1 if m[2]=="m" else 1); d1 = int(m[6])*(-1 if m[5]=="m" else 1)
    done |= (th >= ra0) & (th < ra1) & (ph >= d0) & (ph < d1)
np.savez("/tmp/streams/data/maps/maps_n512.npz", cov=cov.astype(np.float32), depth_g=np.nan_to_num(dg).astype(np.float32),
         depth_r=np.nan_to_num(dr).astype(np.float32), ebv=np.nan_to_num(ebv, nan=9).astype(np.float32), done=done, **psf,
         **{"n_" + k: v for k, v in maps.items()})
print(len(files), "sweeps", {k: int(v.sum()) for k, v in maps.items() if k.startswith("on")})
