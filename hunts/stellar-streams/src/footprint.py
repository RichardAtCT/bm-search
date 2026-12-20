"""Footprint, masks and regions on nside-512 nest pixels."""
import numpy as np, healpy as hp, pandas as pd, os
NSIDE = 512
MAPS = os.environ.get("STREAMS_MAPS", "/tmp/streams/data/maps/maps_n512.npz")   # v2: data/maps/v2/maps_v2.npz
MASKS = "/tmp/streams/config/masks.csv"   # name, ra, dec, radius_deg
B_MIN = 30.0

def sgr_B(ra, dec):
    """Latitude (deg) from the Sagittarius debris plane, pole (l, b) = (273.75, -13.46) (Majewski et al. 2003)."""
    from astropy.coordinates import SkyCoord; import astropy.units as u
    pole = SkyCoord(l=273.75*u.deg, b=-13.46*u.deg, frame="galactic").icrs
    v = hp.ang2vec(np.atleast_1d(ra), np.atleast_1d(dec), lonlat=True); p = hp.ang2vec(pole.ra.deg, pole.dec.deg, lonlat=True)
    return np.degrees(np.arcsin(np.clip(v @ p, -1, 1)))

def radec():
    return hp.pix2ang(NSIDE, np.arange(hp.nside2npix(NSIDE)), nest=True, lonlat=True)

def region_mask(name):
    ra, dec = radec()
    dev = ((ra >= 300) | (ra < 30)) & (dec >= -65) & (dec <= -20)
    if name == "dev": return dev
    if name == "heldout": return ~dev
    return np.ones_like(dev)

def load(path=MAPS):
    z = np.load(path); F = {k: z[k] for k in z.files}
    ra, dec = radec()
    from astropy.coordinates import SkyCoord; import astropy.units as u
    b = SkyCoord(ra*u.deg, dec*u.deg).galactic.b.deg
    us = (F["cov"] >= 0.5) & (F["depth_g"] >= 24.0) & (F["depth_r"] >= 23.5) & (F["ebv"] < 0.15) & (np.abs(b) > B_MIN) & F["done"]
    if os.path.exists(MASKS):
        vec = hp.ang2vec(ra, dec, lonlat=True)
        for _, m in pd.read_csv(MASKS).iterrows():
            pp = hp.query_disc(NSIDE, hp.ang2vec(m.ra, m.dec, lonlat=True), np.radians(m.radius_deg), nest=True)
            us[pp] = False
    F["usable"] = us
    return F
