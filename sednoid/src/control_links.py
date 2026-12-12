"""Chance-pair control: rerun the cross-night pair test with the second night's candidates displaced
by fixed sky offsets (no real object can link). usage: control_links.py FIELD"""
import sys, numpy as np, pandas as pd
G = pd.read_csv(f'out/{sys.argv[1]}/good_candidates.csv'); cosd = np.cos(np.radians(G.dec.mean()))
nights = sorted(G.night.unique())
def count(offE, offN):
    n = 0
    for i, n1 in enumerate(nights):
        A = G[G.night == n1]
        for n2 in nights[i+1:]:
            B = G[G.night == n2]
            bE = (B.ra.values - G.ra.mean())*cosd*3600 + offE; bN = (B.dec.values - G.dec.mean())*3600 + offN
            for a in A.itertuples():
                dt = (B.mjd_mid.values - a.mjd_mid)*24
                pE = a.vE_as_hr*dt; pN = a.vN_as_hr*dt
                oE = bE - (a.ra - G.ra.mean())*cosd*3600; oN = bN - (a.dec - G.dec.mean())*3600
                err = np.hypot(oE - pE, oN - pN)
                dv = np.hypot(B.vE_as_hr.values - a.vE_as_hr, B.vN_as_hr.values - a.vN_as_hr)
                n += ((err < 4 + 0.08*np.hypot(pE, pN)) & (dv < 0.4)).sum()
    return n
offs = [(300, 0), (-300, 0), (0, 300), (0, -300), (212, 212), (-212, -212)]
c = [count(*o) for o in offs]
print('real offset 0:', count(0, 0), ' control pairs per offset:', c, ' mean', np.mean(c))
