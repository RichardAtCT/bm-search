"""Physically plausible sky-plane rates for distant bound Solar System objects.
Units: rates returned in arcsec/hr (east = RA*cos(Dec) increasing, north)."""
import numpy as np
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel
import astropy.units as u

AU_KM = 1.495978707e8
GM_SUN = 1.32712440018e11  # km^3/s^2

def earth_helio(mjd):
    t = Time(mjd, format='mjd', scale='utc')
    pe, ve = get_body_barycentric_posvel('earth', t)
    ps, vs = get_body_barycentric_posvel('sun', t)
    r = (pe - ps).xyz.to(u.au).value
    v = (ve - vs).xyz.to(u.au / u.day).value
    return r, v

def unit(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.array([np.cos(d)*np.cos(a), np.cos(d)*np.sin(a), np.sin(d)])

def rate_cloud(ra, dec, mjd, dmin=40., dmax=1000., n=20000, seed=1):
    """Sample apparent rates (arcsec/hr E,N) for heliocentric distances dmin..dmax
    (uniform in 1/d) and isotropic bound velocities up to escape speed."""
    rng = np.random.default_rng(seed)
    rE, vE = earth_helio(mjd)
    uh = unit(ra, dec)
    invd = rng.uniform(1/dmax, 1/dmin, n); d = 1/invd
    # geocentric distance Delta: |rE + D uh| = d
    b = rE @ uh; c = rE @ rE - d**2
    D = -b + np.sqrt(b**2 - c)
    vesc = np.sqrt(2*GM_SUN/(d*AU_KM)) * 86400/AU_KM  # au/day
    vdir = rng.normal(size=(n, 3)); vdir /= np.linalg.norm(vdir, axis=1)[:, None]
    speed = vesc * rng.uniform(0, 1, n)**(1/3)
    vo = vdir*speed[:, None]
    dv = vo - vE
    perp = dv - (dv @ uh)[:, None]*uh
    w = perp / D[:, None]  # rad/day
    a, dd = np.radians(ra), np.radians(dec)
    e = np.array([-np.sin(a), np.cos(a), 0]); nn = np.array([-np.sin(dd)*np.cos(a), -np.sin(dd)*np.sin(a), np.cos(dd)])
    k = 206264.806/24.
    return np.c_[w @ e * k, w @ nn * k], d

if __name__ == '__main__':
    r, d = rate_cloud(177.3, -18.33, 57833.2)
    for lo, hi in [(40, 60), (60, 100), (100, 200), (200, 1000)]:
        m = (d >= lo) & (d < hi); s = np.hypot(*r[m].T)
        print(lo, hi, s.min().round(2), s.max().round(2), np.degrees(np.arctan2(*r[m].T[::-1])).round(0)[:3])
