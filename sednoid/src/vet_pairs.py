"""Vet slow 2-night groups: show per-detection quality and look for the object on the remaining night(s)
in the full candidate lists (S/N>=5, any quality). usage: vet_pairs.py FIELD [vmax]"""
import sys, glob, numpy as np, pandas as pd
fld = sys.argv[1]; vmax = float(sys.argv[2]) if len(sys.argv) > 2 else 2.7
A = pd.concat([pd.read_csv(f).assign(night=f.split('/')[-1][:10], ccd=int(f.split('/')[-1][12:14]))
               for f in glob.glob(f'out/{fld}/*_cand.csv') if len(open(f).read(200).splitlines()) > 1])
A = A[~A.is_fake.astype(bool)]
nights = sorted(A.night.unique())
g = pd.read_csv(f'out/{fld}/linked_groups.csv'); g['v'] = np.hypot(g.vE, g.vN)
for _, r in g[g.v < vmax].iterrows():
    dets = []
    for d in r.dets.split(';'):
        n, c, xy, _ = d.split('/'); x, y = map(int, xy.split(','))
        q = A[(A.night == n) & (A.ccd == int(c[1:])) & (A.x == x) & (A.y == y)].iloc[0]; dets.append(q)
    print(f'== {fld} group {r.group}  v={r.v:.2f}"/hr  mag={r.mag:.2f}  nights={r.n_nights}')
    for q in dets:
        print(f'   {q.night} c{q.ccd} ra={q.ra:.5f} dec={q.dec:.5f} snr={q.snr:.1f} halves={q.snr_h1:.1f}/{q.snr_h2:.1f} static={q.snr_static:.1f} far={q.snr_far:.1f} v=({q.vE_as_hr:.2f},{q.vN_as_hr:.2f})')
    if len(dets) >= 2:
        a, b = dets[0], dets[-1]; dt = (b.mjd_mid - a.mjd_mid)*24
        vE = (b.ra - a.ra)*np.cos(np.radians(a.dec))*3600/dt; vN = (b.dec - a.dec)*3600/dt
        vin = np.mean([[q.vE_as_hr, q.vN_as_hr] for q in dets], axis=0)
        print(f'   mean motion between nights ({vE:.2f},{vN:.2f}) vs in-night ({vin[0]:.2f},{vin[1]:.2f})')
        for n in nights:
            if n in [q.night for q in dets]: continue
            o = A[A.night == n]
            if not len(o): continue
            t = (o.mjd_mid.iloc[0] - a.mjd_mid)*24
            pra = a.ra + vE*t/3600/np.cos(np.radians(a.dec)); pde = a.dec + vN*t/3600
            sep = np.hypot((o.ra - pra)*np.cos(np.radians(a.dec)), o.dec - pde)*3600
            dv = np.hypot(o.vE_as_hr - vE, o.vN_as_hr - vN)
            m = o[(sep < 6) & (dv < 0.8)].assign(sep=sep[(sep < 6) & (dv < 0.8)])
            print(f'   {n}: predicted ({pra:.5f},{pde:.5f}); matches:', 'none' if not len(m) else
                  m[['ccd', 'snr', 'snr_h1', 'snr_h2', 'snr_static', 'sep']].round(1).to_dict('records'))
