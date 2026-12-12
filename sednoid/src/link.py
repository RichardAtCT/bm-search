"""Clean per-CCD-night candidates and link them across nights.
usage: link.py FIELD
Rates in arcsec/hr (vE = d(RA cosDec)/dt, vN = dDec/dt)."""
import sys, os, glob, json
import numpy as np, pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
field = sys.argv[1]; od = f'{ROOT}/out/{field}'
SNR_MIN, HALF_MIN = 5.0, 2.5

rows = []
for f in sorted(glob.glob(f'{od}/*_cand.csv')):
    base = os.path.basename(f)[:-9]; night, ccd = base.split('_c')
    try: c = pd.read_csv(f)
    except pd.errors.EmptyDataError: continue
    if not len(c): continue
    c['night'] = night; c['ccd'] = int(ccd); rows.append(c)
C = pd.concat(rows, ignore_index=True)
C = C[~C.is_fake]
# column artefacts: >=3 candidates (snr>=5) within 3 binned px in x on one CCD-night
C['col_art'] = False
for (n, k), g in C[C.snr >= SNR_MIN].groupby(['night', 'ccd']):
    xs = g.x.values; ys = g.y.values
    cnt = np.array([((np.abs(xs - x) <= 1) & (np.abs(ys - y) > 20)).sum() for x, y in zip(xs, ys)])
    # density-aware: expected chance count in a 3-px-wide strip of a ~1020-px-wide CCD
    lam = len(xs)*3/1020.
    thr = max(3, int(np.ceil(lam + 5*np.sqrt(lam))))
    C.loc[g.index[cnt >= thr], 'col_art'] = True
if 'snr_far' not in C: C['snr_far'] = 0.0
C['snr_far'] = C.snr_far.fillna(0)
C.loc[(C.x < 15) | (C.y < 15), 'good_edge'] = True
C['good'] = (C.snr >= SNR_MIN) & (C.snr_static < 0.4*C.snr) & (C.snr_far < 0.4*C.snr) & (C.snr_h1 >= HALF_MIN) & (C.snr_h2 >= HALF_MIN) & (np.minimum(C.snr_h1, C.snr_h2) >= 0.35*C.snr) & ~C.col_art
G = C[C.good].reset_index(drop=True)
print('candidates', len(C), 'good', len(G), 'snr>=6 good', (G.snr >= 6).sum())

# link across nights: predict position with the first night's rate
nights = sorted(G.night.unique())
links = []
cosd = np.cos(np.radians(G.dec.mean()))
for i, n1 in enumerate(nights):
    A = G[G.night == n1]
    for n2 in nights[i+1:]:
        B = G[G.night == n2]
        for a in A.itertuples():
            dt = (B.mjd_mid.values - a.mjd_mid)*24
            pE = a.vE_as_hr*dt; pN = a.vN_as_hr*dt
            oE = (B.ra.values - a.ra)*cosd*3600; oN = (B.dec.values - a.dec)*3600
            mot = np.hypot(pE, pN)
            err = np.hypot(oE - pE, oN - pN)
            dv = np.hypot(B.vE_as_hr.values - a.vE_as_hr, B.vN_as_hr.values - a.vN_as_hr)
            ok = (err < 4 + 0.08*mot) & (dv < 0.4)
            for j in np.nonzero(ok)[0]:
                b = B.iloc[j]
                links.append(dict(i1=a.Index, i2=B.index[j], n1=n1, n2=n2, err_as=err[j], dv=dv[j], snr1=a.snr, snr2=b.snr,
                                  ra1=a.ra, dec1=a.dec, vE=a.vE_as_hr, vN=a.vN_as_hr))
L = pd.DataFrame(links)
G.to_csv(f'{od}/good_candidates.csv', index=False); L.to_csv(f'{od}/links.csv', index=False)
print('pair links', len(L))
if len(L):
    # chains: detections linked on >=3 nights
    from collections import defaultdict
    adj = defaultdict(set)
    for r in L.itertuples(): adj[r.i1].add(r.i2); adj[r.i2].add(r.i1)
    seen, groups = set(), []
    for k in adj:
        if k in seen: continue
        st, comp = [k], set()
        while st:
            x = st.pop()
            if x in comp: continue
            comp.add(x); st.extend(adj[x] - comp)
        seen |= comp; groups.append(sorted(comp))
    out = []
    for gi, comp in enumerate(groups):
        d = G.loc[comp]
        out.append(dict(group=gi, n_det=len(d), n_nights=d.night.nunique(), snr_sum=float(np.sqrt((d.snr**2).sum())),
                        ra=d.ra.iloc[0], dec=d.dec.iloc[0], vE=d.vE_as_hr.mean(), vN=d.vN_as_hr.mean(), mag=d.mag.median(),
                        dets=';'.join(f'{r.night}/c{r.ccd}/{r.x},{r.y}/snr{r.snr:.1f}' for r in d.itertuples())))
    O = pd.DataFrame(out).sort_values(['n_nights', 'snr_sum'], ascending=False)
    O.to_csv(f'{od}/linked_groups.csv', index=False)
    print(O.head(20).to_string())
