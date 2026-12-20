"""Tests A and B of prereg/audit.md: O/E of NSS flags for each host class against its same-sky field controls."""
import pandas as pd, numpy as np, json
h = pd.read_parquet('../work/hosts_plx.parquet'); c = pd.read_parquet('../work/controls.parquet')
rng = np.random.default_rng(20261220)
FL = ['f_acc', 'f_orb', 'f_res', 'f_any']
cr = c.groupby('host_sid')[FL].mean(); cn = c.groupby('host_sid').size()
h = h[h.sid.isin(cr.index)].copy()
for f in FL: h['e_' + f] = h.sid.map(cr[f])
def oe(d, f, nsim=100_000, nboot=2000):
    o = int(d[f].sum()); p = d['e_' + f].values; e = p.sum()
    sims = (rng.random((nsim // 10, len(p))) < p).sum(1) if len(p) < 3000 else None
    sims = np.concatenate([(rng.random((nsim // 10, len(p))) < p).sum(1) for _ in range(10)])
    p_hi = (sims >= o).mean(); p_lo = (sims <= o).mean()
    idx = rng.integers(0, len(d), (nboot, len(d))); ob = d[f].values[idx].sum(1); eb = p[idx].sum(1)
    lo, hi = np.percentile(ob / np.maximum(eb, 1e-9), [2.5, 97.5])
    return dict(n=len(d), O=o, E=round(e, 2), OE=round(o / e, 3) if e > 0 else None, ci95=[round(lo, 3), round(hi, 3)], p_excess=p_hi, p_deficit=p_lo)
res = {}
for cls in ['HJ', 'SP']:
    for f in FL: res[f'A/{cls}/{f}'] = oe(h[h.cls == cls], f)
ground = ['WASP','HAT','KELT','Qatar','XO','TrES','NGTS','MASCARA']
subs = {'TESS HJ': (h.cls=='HJ') & (h.survey=='TESS'), 'TESS SP': (h.cls=='SP') & (h.survey=='TESS'),
        'Kepler+K2 HJ': (h.cls=='HJ') & h.survey.isin(['Kepler','K2']), 'Kepler+K2 SP': (h.cls=='SP') & h.survey.isin(['Kepler','K2']),
        'ground HJ': (h.cls=='HJ') & h.survey.isin(ground), 'SP with mass': (h.cls=='SP') & (h.pl_bmassprov=='Mass'),
        'SP radius only': (h.cls=='SP') & (h.pl_bmassprov!='Mass')}
for k, m in subs.items():
    for f in ['f_acc', 'f_any']: res[f'B/{k}/{f}'] = oe(h[m], f)
json.dump(res, open('../out/testAB.json', 'w'), indent=1)
t = pd.DataFrame(res).T; print(t.to_string())
a = {cls: res[f'A/{cls}/f_acc'] for cls in ['HJ','SP']}
sp_def = a['SP']['OE'] < 1 and a['SP']['p_deficit'] < 0.01 and a['HJ']['ci95'][0] <= 1 <= a['HJ']['ci95'][1]
hj_exc = a['HJ']['OE'] > 1 and a['HJ']['p_excess'] < 0.01 and a['SP']['ci95'][0] <= 1 <= a['SP']['ci95'][1]
print('DECISION (acc):', 'SP deficit' if sp_def and not hj_exc else 'HJ excess' if hj_exc and not sp_def else 'both' if sp_def and hj_exc else 'neither/mixed')
