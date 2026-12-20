"""Combine v2 per-sweep sparse maps into nside-512 maps (float32) in data/maps/v2/maps_v2.npz, plus the
footprint fields (cov, depth, ebv, psf, done) from the randoms exactly as v1 (aggregate_maps.py)."""
import glob, re, sys, numpy as np, healpy as hp
NSIDE = 512; NPIX = hp.nside2npix(NSIDE)
files = sorted(glob.glob("/tmp/streams/data/maps/v2/per_sweep/*.npz"))
maps = {}
for f in files:
    z = np.load(f); p = z["pix"]
    for k in z.files:
        if k in ("pix", "n_gaia_matched"): continue
        if k not in maps: maps[k] = np.zeros(NPIX, np.float32)
        maps[k][p] += z[k]          # pixels are unique within a sweep; sweeps do not overlap
rnd = [np.load(f) for f in sorted(glob.glob("/tmp/streams/data/raw/randoms_*_n512.npz"))]
n_ok = sum(r["n_ok"] for r in rnd)
dens = 2500.0 * len(rnd) * hp.nside2pixarea(NSIDE, degrees=True)
with np.errstate(all="ignore"):
    cov = np.clip(n_ok / dens, 0, 1.0)
    dg = sum(r["dg"] for r in rnd) / n_ok; dr = sum(r["dr"] for r in rnd) / n_ok; ebv = sum(r["ebv"] for r in rnd) / n_ok
    psf_g = np.nan_to_num(sum(r["sg"] for r in rnd) / n_ok); psf_r = np.nan_to_num(sum(r["sr"] for r in rnd) / n_ok)
done = np.zeros(NPIX, bool)
th, ph = hp.pix2ang(NSIDE, np.arange(NPIX), nest=True, lonlat=True)
for f in files:
    m = re.search(r"sweep-(\d{3})([mp])(\d{3})-(\d{3})([mp])(\d{3})", f)
    ra0, ra1 = int(m[1]), int(m[4]); d0 = int(m[3])*(-1 if m[2]=="m" else 1); d1 = int(m[6])*(-1 if m[5]=="m" else 1)
    done |= (th >= ra0) & (th < ra1) & (ph >= d0) & (ph < d1)
np.savez("/tmp/streams/data/maps/v2/maps_v2.npz", cov=cov.astype(np.float32), depth_g=np.nan_to_num(dg).astype(np.float32),
         depth_r=np.nan_to_num(dr).astype(np.float32), ebv=np.nan_to_num(ebv, nan=9).astype(np.float32), done=done,
         psf_g=psf_g.astype(np.float32), psf_r=psf_r.astype(np.float32), **maps)
print(len(files), "sweeps", len(maps), "maps")
