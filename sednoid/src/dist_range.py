"""Bound-orbit distance range for single-night candidates from the in-night rate. usage: dist_range.py FIELD [snrmin]"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, 'src'); import fit3d
AU = 1.495978707e8
def drange(mjd, ra, de, vE, vN):
    obs = [(mjd + h/24, ra + vE*h/3600/np.cos(np.radians(de)), de + vN*h/3600) for h in (-2.5, 0, 2.5)]
    ok = []
    for D in np.r_[np.arange(10, 100, 1.0), np.arange(100, 600, 5.0)]:
        for vr in np.arange(-5, 5.01, 1.0):
            x, chi, r0, e1, e2, u0, vrr = fit3d.fit(obs, D, vr)
            v = np.linalg.norm(vrr*u0 + x[0]*e1 + x[1]*e2)*AU/86400
            if v <= 42.1/np.sqrt(np.linalg.norm(r0)) and chi < 1.0: ok.append(D); break
    return (min(ok), max(ok)) if ok else (np.nan, np.nan)
if __name__ == '__main__':
    f = sys.argv[1]; smin = float(sys.argv[2]) if len(sys.argv) > 2 else 6
    g = pd.read_csv(f'out/{f}/good_candidates.csv'); g = g[(g.snr >= smin) & (np.hypot(g.vE_as_hr, g.vN_as_hr) < 3.0) & (np.minimum(g.snr_h1, g.snr_h2) >= 0.4*g.snr) & (g.snr_static < 0.25*g.snr) & (g.snr_far < 0.25*g.snr)].copy()
    print('to fit', len(g), flush=True)
    r = [drange(q.mjd_mid, q.ra, q.dec, q.vE_as_hr, q.vN_as_hr) for q in g.itertuples()]
    g['dmin'], g['dmax'] = np.array(r).T
    g.to_csv(f'out/{f}/good_dist.csv', index=False)
    s = g[g.dmin >= 50].sort_values('snr', ascending=False)
    print(f, 'good snr>=', smin, len(g), ' bound dmin>=50 au:', len(s))
    print(s[['night', 'ccd', 'x', 'y', 'ra', 'dec', 'snr', 'snr_h1', 'snr_h2', 'snr_static', 'vE_as_hr', 'vN_as_hr', 'mag', 'dmin', 'dmax']].round(3).to_string())
