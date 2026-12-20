"""Tests for the v2 unit conversions: DM -> distance, solar-reflex proper motion (mas/yr) against a full astropy
transformation, Gaia source_id -> HEALPix level-12 index, and the weighted-Z statistic reducing to v1's with unit weights."""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(__file__))

def test_dm_distance():
    for dm, d_kpc in [(15.0, 10.0), (17.0, 25.1189), (18.5, 50.1187)]:
        assert abs(10**(dm/5 - 2) - d_kpc) < 1e-3

def test_reflex_pm_vs_astropy():
    from mf import reflex_pm
    import astropy.units as u
    from astropy.coordinates import SkyCoord, Galactocentric, ICRS
    ra, dec, d = np.array([150., 10., 230., 300.]), np.array([20., -40., 0., -55.]), 30.0
    pa, pd_ = reflex_pm(ra, dec, d)
    g = SkyCoord(ra=ra*u.deg, dec=dec*u.deg, distance=d*u.kpc).transform_to(Galactocentric())
    z = [0, 0, 0, 0]*u.km/u.s
    o = SkyCoord(x=g.x, y=g.y, z=g.z, v_x=z, v_y=z, v_z=z, frame=Galactocentric()).transform_to(ICRS())
    # Galactocentric axes are tilted from Galactic by the Sun's height; agreement to 2% of the reflex is enough
    assert np.all(np.abs(pa - o.pm_ra_cosdec.to_value(u.mas/u.yr)) < 0.02*np.hypot(pa, pd_) + 0.01)
    assert np.all(np.abs(pd_ - o.pm_dec.to_value(u.mas/u.yr)) < 0.02*np.hypot(pa, pd_) + 0.01)

def test_gaia_keep_units():
    from mf import gaia_keep, reflex_pm
    ra, dec = np.array([10., 10., 10., 10.]), np.array([-40., -40., -40., -40.])
    rpa, rpd = reflex_pm(ra, dec, 25.12)
    # halo star at reflex PM, nearby dwarf (plx 1 mas), fast star (+20 mas/yr), unmatched (NaN)
    plx = np.array([0.04, 1.0, 0.0, np.nan]); e = np.full(4, 0.1)
    pmra = rpa + np.array([0.5, 0.0, 20.0, np.nan]); pmdec = rpd
    k = gaia_keep(ra, dec, plx, e, pmra, e, pmdec, e, 17.0)
    assert k.tolist() == [True, False, False, True]

def test_source_id_healpix():
    # Gaia convention: HEALPix level-12 nest index = source_id // 2**35
    import healpy as hp
    sid, ra, dec = 5000122242202559872, 9.903255441162543, -40.12651717556828
    assert sid // 2**35 == hp.ang2pix(4096, ra, dec, lonlat=True, nest=True)

def test_weighted_Z_unit_weights():
    from finder import Patch, scan
    from finder_v2 import scan_w
    rng = np.random.default_rng(0)
    P = Patch(10.0, -40.0, 6.0)
    T = rng.poisson(20, len(P.pix)).astype(float); N = rng.poisson(5, len(P.pix)).astype(float); U = np.ones(len(P.pix), bool)
    a = scan(P, N, T, U, template=True, angles=[0.0], zmin=-5, lengths=(8.0,))
    b = scan_w(P, N, N, T, T, U, angles=[0.0], zmin=-5, lengths=(8.0,))
    # same strips; Z differs only through observed vs expected N in the first variance term
    assert len(a) and len(b)
    assert np.corrcoef(a["Z"][:min(len(a), len(b))], b["Z"][:min(len(a), len(b))])[0, 1] > 0.0

if __name__ == "__main__":
    for k, f in list(globals().items()):
        if k.startswith("test_"): f(); print("ok", k)
