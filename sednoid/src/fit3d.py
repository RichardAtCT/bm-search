"""Straight-line 3D fit (fine for >50 au over weeks) to sky positions; grid over distance and radial velocity.
Predict positions at other epochs with ranges."""
import numpy as np, json, sys
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
import astropy.units as u
def earth(mjd):
    return np.array([get_body_barycentric('earth', Time(m, format='mjd')).xyz.to(u.au).value for m in np.atleast_1d(mjd)])
def unit(ra, dec):
    a, d = np.radians(ra), np.radians(dec); return np.array([np.cos(d)*np.cos(a), np.cos(d)*np.sin(a), np.sin(d)]).T
def radec(v):
    v = v/np.linalg.norm(v, axis=-1, keepdims=True); return np.degrees(np.arctan2(v[..., 1], v[..., 0])) % 360, np.degrees(np.arcsin(v[..., 2]))
def fit(obs, D, vr_kms):
    """obs: list of (mjd, ra, dec). Fixed geocentric distance D (au) at t0=obs[0] and radial velocity -> LSQ tangential velocity."""
    mjd = np.array([o[0] for o in obs]); t = mjd - mjd[0]
    E = earth(mjd); u0 = unit(obs[0][1], obs[0][2]); r0 = E[0] + D*u0
    # tangential basis at t0
    e1 = np.cross([0, 0, 1], u0); e1 /= np.linalg.norm(e1); e2 = np.cross(u0, e1)
    vr = vr_kms*86400/1.495978707e8
    def resid(p):
        v = vr*u0 + p[0]*e1 + p[1]*e2
        R = r0 + np.outer(t, v) - E
        ra, de = radec(R)
        return np.r_[(ra - [o[1] for o in obs])*np.cos(np.radians(de))*3600, (de - [o[2] for o in obs])*3600]
    from scipy.optimize import least_squares
    s = least_squares(resid, [0, 0])
    return s.x, (s.fun**2).sum(), r0, e1, e2, u0, vr
def predict(obs, sol, mjds):
    (p, chi2, r0, e1, e2, u0, vr) = sol
    v = vr*u0 + p[0]*e1 + p[1]*e2; t = np.array(mjds) - obs[0][0]
    return radec(r0 + np.outer(t, v) - earth(mjds))
if __name__ == '__main__':
    obs = json.loads(sys.argv[1]); targets = json.loads(sys.argv[2]); sig = float(sys.argv[3]) if len(sys.argv) > 3 else 0.5
    rows = []
    for D in np.arange(20, 300, 1.0):
        for vr in np.arange(-6, 6.01, 1.0):
            sol = fit(obs, D, vr)
            if sol[1] < 9*sig**2*len(obs):  # rough acceptance
                ra, de = predict(obs, sol, targets)
                rh = np.linalg.norm(sol[2] - np.array([0, 0, 0]))
                vt = np.linalg.norm(vr*sol[5] + sol[0][0]*sol[3] + sol[0][1]*sol[4])*1.495978707e8/86400
                rows.append([D, vr, sol[1], vt, *ra, *de])
    rows = np.array(rows)
    print('accepted', len(rows), 'D range', rows[:, 0].min() if len(rows) else None, rows[:, 0].max() if len(rows) else None)
    k = len(targets)
    for i, m in enumerate(targets):
        ra, de = rows[:, 4+i], rows[:, 4+k+i]
        print(m, 'RA %.4f-%.4f  Dec %.4f-%.4f' % (ra.min(), ra.max(), de.min(), de.max()))
    np.save('/tmp/fit_rows.npy', rows)
