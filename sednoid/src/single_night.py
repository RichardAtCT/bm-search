"""Single-night fields: list slow good candidates (rate < vmax) for inspection. usage: single_night.py FIELD [vmax] [snrmin]"""
import sys, numpy as np, pandas as pd
f = sys.argv[1]; vmax = float(sys.argv[2]) if len(sys.argv) > 2 else 2.7; smin = float(sys.argv[3]) if len(sys.argv) > 3 else 7
g = pd.read_csv(f'out/{f}/good_candidates.csv'); g['v'] = np.hypot(g.vE_as_hr, g.vN_as_hr)
s = g[(g.v < vmax) & (g.snr >= smin)].sort_values('snr', ascending=False)
print(f, 'good', len(g), 'slow', (g.v < vmax).sum(), 'slow snr>=', smin, len(s))
print(s[['night', 'ccd', 'x', 'y', 'ra', 'dec', 'mjd_mid', 'snr', 'snr_h1', 'snr_h2', 'snr_static', 'snr_far', 'vE_as_hr', 'vN_as_hr', 'mag']].round(4).to_string())
