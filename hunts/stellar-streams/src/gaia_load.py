"""Load cached Gaia DR4 rows (data/raw/gaia_dr4) for a set of nside-16 (nest) pixels and match them to DR11 stars.
A level-4 pixel is read from p16_<p>.csv.gz if present, else from its level-5 children l5_<4p+c>.csv.gz
(written by an earlier run that split capped answers); never both, so no duplicates."""
import os, glob, numpy as np, pandas as pd, healpy as hp
from scipy.spatial import cKDTree
D = "/tmp/streams/data/raw/gaia_dr4/"
COLS = ["ra", "dec", "parallax", "parallax_error", "pmra", "pmra_error", "pmdec", "pmdec_error"]

def files_for(p):
    f = f"{D}p16_{p}.csv.gz"
    if os.path.exists(f): return [f]
    ch = [f"{D}l5_{4*p + c}.csv.gz" for c in range(4)]
    return ch if all(os.path.exists(x) for x in ch) else None

def load_pixels(pix16):
    out, missing = [], []
    for p in pix16:
        fs = files_for(int(p))
        if fs is None: missing.append(int(p)); continue
        out += [pd.read_csv(f, usecols=COLS) for f in fs]
    return (pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=COLS)), missing

def match(ra, dec, g, tol_arcsec=1.0):
    """Return Gaia DR4 columns (NaN where unmatched) for DR11 stars at ra, dec (deg), and the list of missing
    Gaia pixels (stars there are treated as unmatched; the caller decides whether that is acceptable)."""
    pix16 = np.unique(hp.ang2pix(16, ra, dec, lonlat=True, nest=True))
    G, missing = load_pixels(pix16)
    if missing:   # pixels never fetched because they hold no sky at |b| > 28 are harmless (footprint is |b| > 30)
        from astropy.coordinates import SkyCoord; import astropy.units as u
        p = hp.ang2pix(16, ra, dec, lonlat=True, nest=True); hi = np.abs(SkyCoord(ra*u.deg, dec*u.deg).galactic.b.deg) > 29.5
        missing = [m for m in missing if np.any(hi & (p == m))]
    res = {c: np.full(len(ra), np.nan) for c in COLS[2:]}
    if len(G) == 0: return res, missing
    vg = hp.ang2vec(G.ra.values, G.dec.values, lonlat=True); vs = hp.ang2vec(ra, dec, lonlat=True)
    dist, j = cKDTree(vg).query(vs, distance_upper_bound=np.radians(tol_arcsec/3600))
    ok = np.isfinite(dist)
    for c in COLS[2:]: res[c][ok] = G[c].values[j[ok]]
    return res, missing
