"""Matched-filter search of one nside-8 NEST HEALPix patch of LS DR11.
Usage: python search.py <patch8> [<patch8> ...]
Writes out/peaks/p8_<patch>.csv (all local maxima with sig >= SIG_KEEP) and a JSON summary."""
import sys, os, json, glob, time
import numpy as np, pandas as pd, healpy as hp
from scipy import ndimage
sys.path.insert(0, os.path.dirname(__file__))
from iso import FastIso
from mfilter import tangent, untangent, Grid, coverage_map, significance_map

RAW = os.environ.get("MWS_RAW", "/tmp/mws/data/raw/ls11")
OUT = os.environ.get("MWS_OUT", "/tmp/mws/out")
CFG = dict(glim=23.5, gbright=16.0, dms=list(np.arange(16.0, 23.01, 0.5)), aps_arcmin=[1.5, 3.0, 6.0, 12.0],
           pix_deg=0.01, sig_keep=4.0, maskbits=2 | 2048 | 4096 | 8192, w0=0.1, k=2.0)
ISO = None

SWEEPS = os.environ.get("MWS_SWEEPS", "/tmp/mws/data/sweeps")
AVAIL = set(x[:-5] for x in open("/tmp/mws/sweeps_needed.txt").read().split())
FOOT = set(int(x) for x in open(os.environ.get("MWS_FOOT", "/tmp/mws/pix32_south.txt")).read().split())

def sweep_name(r1, d1):
    f = lambda v: ('p' if v >= 0 else 'm') + f'{abs(v):03d}'
    return f'sweep-{r1:03d}{f(d1)}-{r1+5:03d}{f(d1+5)}'

def load_patch(p8, half):
    th, ph = hp.pix2ang(8, p8, nest=True); ra0, dec0 = np.degrees(ph), 90 - np.degrees(th)
    vec = hp.ang2vec(ra0, dec0, lonlat=True)
    need = hp.query_disc(32, vec, np.radians(half*1.42 + 0.2), inclusive=True, nest=True)
    need = set(int(p) for p in need) & FOOT
    # sweeps touching any needed pixel (sample pixel boundaries)
    names = set()
    for p in need:
        b = hp.boundaries(32, p, step=4, nest=True); r, d = hp.vec2ang(b.T, lonlat=True)
        c = hp.pix2ang(32, p, nest=True, lonlat=True)
        for rr, dd in zip(np.r_[r, c[0]], np.r_[d, c[1]]):
            names.add(sweep_name(int(np.floor(rr/5)*5) % 360, int(np.floor(dd/5)*5)))
    frames, missing = [], []
    notyet = [n for n in names if n in AVAIL and not os.path.exists(f"{SWEEPS}/{n}.parquet")]
    if notyet: return ra0, dec0, None, sorted(need), notyet
    for n in sorted(names):
        f = f"{SWEEPS}/{n}.parquet"
        if os.path.exists(f):
            x = pd.read_parquet(f); frames.append(x[x.p32.isin(need)])
        else: missing.append(n)
    d = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=["ra","dec","g","r","snr_g","snr_r","maskbits","p32"])
    return ra0, dec0, d, sorted(need), missing

def run(p8):
    global ISO
    if ISO is None: ISO = FastIso(w0=CFG["w0"], k=CFG["k"])
    half = 5.4
    ra0, dec0, d, need, missing = load_patch(p8, half)
    if set(missing) & AVAIL: return None
    own = hp.nest2ring(8, p8)  # unused, keep for reference
    d = d[np.isfinite(d.g) & np.isfinite(d.r) & ((d.maskbits.astype(int) & CFG["maskbits"]) == 0)]
    G = Grid(ra0, dec0, half, CFG["pix_deg"])
    x, y = tangent(d.ra.values, d.dec.values, ra0, dec0)
    cov = coverage_map(G, x, y)
    g = d.g.values; gr = (d.g - d.r).values
    sgr = 1.0857*np.hypot(1/d.snr_g.values, 1/d.snr_r.values)
    bright = (g < CFG["glim"]) & (g > CFG["gbright"])
    rows = []
    for dm in CFG["dms"]:
        m = bright & ISO.select(g, gr, sgr, dm)
        H = G.hist(x[m], y[m])
        for ap in CFG["aps_arcmin"]:
            rap = ap/60/G.pix; rin = max(15.0, 3*ap)/60/G.pix; rout = 2*rin
            sig, n, lam = significance_map(H, cov, rap, rin, rout)
            s0 = np.nan_to_num(sig, nan=-99)
            mx = ndimage.maximum_filter(s0, size=int(2*rap) | 1)
            iy, ix = np.nonzero((s0 == mx) & (s0 >= CFG["sig_keep"]))
            if len(iy) == 0: continue
            cx, cy = G.cell_xy(iy, ix); ra, de = untangent(cx, cy, ra0, dec0)
            inpatch = hp.ang2pix(8, ra, de, lonlat=True, nest=True) == p8
            for k in np.nonzero(inpatch)[0]:
                rows.append(dict(ra=ra[k], dec=de[k], sig=s0[iy[k], ix[k]], n=n[iy[k], ix[k]], lam=lam[iy[k], ix[k]],
                                 dm=dm, ap=ap, nsel=int(m.sum())))
    P = pd.DataFrame(rows)
    os.makedirs(f"{OUT}/peaks", exist_ok=True)
    P.to_csv(f"{OUT}/peaks/p8_{p8}.csv", index=False)
    summ = dict(p8=int(p8), ra0=ra0, dec0=dec0, nstars=len(d), n_need=len(need), missing=missing,
                cov_frac=float(cov.mean()), npeaks=len(P), cfg={k: (list(map(float, v)) if isinstance(v, list) else v) for k, v in CFG.items()})
    json.dump(summ, open(f"{OUT}/peaks/p8_{p8}.json", "w"))
    return summ

if __name__ == "__main__":
    for a in sys.argv[1:]:
        t = time.time(); s = run(int(a))
        if s is None: print(a, "not ready", flush=True); continue
        print(a, s["nstars"], s["npeaks"], len(s["missing"]), f"{time.time()-t:.0f}s", flush=True)
