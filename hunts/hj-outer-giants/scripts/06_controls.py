"""Test A controls: field pool -> parallax (gaia_source, else the NSS solution's) -> |dplx|/plx_host < 0.2, not an NEA host
-> 5 lowest random_index per host -> NSS flags for hosts and controls. Prereg prereg/audit.md (Test A)."""
import glob, pandas as pd, numpy as np
from q import q, GAIA
R = 2.0
pool = pd.concat([pd.read_parquet(f) for f in glob.glob(f'../raw/field_R{R}/*.parquet')])
pool['source_id'] = pool.source_id.astype('int64')
h = pd.read_parquet('../work/hosts.parquet'); h = h[h.cls.isin(['HJ','SP'])]
nea_ids = set(pd.read_parquet('../work/hosts.parquet').sid)
pool = pool[~pool.source_id.isin(nea_ids)]
TABS = {'acc':'nss_acceleration_astro','orb':'nss_two_body_orbit','res':'nss_resolved_pair','mult':'nss_multiple_orbits'}
def nss(ids, tag):
    ids = sorted(set(map(str, ids))); out = {}
    for k, t in TABS.items():
        parts = [q(f'{tag}_{k}_{i//500:03d}', GAIA, f'SELECT source_id, solution_type, parallax FROM gaiadr4.{t} WHERE source_id IN ({",".join(ids[i:i+500])})') for i in range(0, len(ids), 500)]
        d = pd.concat(parts) if parts else pd.DataFrame(columns=['source_id','solution_type','parallax'])
        d['source_id'] = d.source_id.astype('int64'); out[k] = d.drop_duplicates('source_id').set_index('source_id')
    return out
# 1. NSS parallax for pool stars whose gaia_source parallax is null
nullp = pool[pool.parallax.isna()].source_id.unique(); print('pool', len(pool), 'null plx', len(nullp))
n1 = nss(nullp, 'poolnull')
for k in TABS: pool[f'plx_{k}'] = pool.source_id.map(n1[k].parallax)
pool['plx'] = pool.parallax.fillna(pool.plx_acc).fillna(pool.plx_orb).fillna(pool.plx_res).fillna(pool.plx_mult)
# 2. host parallax the same way
nh = nss(h.sid, 'hostsplx')
for k in TABS: h[f'plx_{k}'] = h.sid.map(nh[k].parallax)
h['plx'] = h.parallax.fillna(h.plx_acc).fillna(h.plx_orb).fillna(h.plx_res).fillna(h.plx_mult).fillna(1000 / h.sy_dist)
pool = pool.merge(h[['sid','plx']].rename(columns={'sid':'host_sid','plx':'host_plx'}), on='host_sid')
pool = pool[(pool.plx - pool.host_plx).abs() < 0.2 * pool.host_plx]
ctrl = pool.sort_values('random_index').groupby('host_sid').head(5).copy()
print('hosts with >=1 control', ctrl.host_sid.nunique(), 'of', len(h), '; controls', len(ctrl), '; per host', ctrl.groupby('host_sid').size().value_counts().sort_index().to_dict())
# 3. NSS flags for controls
nc = nss(ctrl.source_id, 'ctrlflags')
for k in TABS: ctrl[f'{k}_type'] = ctrl.source_id.map(nc[k].solution_type)
ctrl['f_acc'] = ctrl.acc_type.notna(); ctrl['f_orb'] = ctrl.orb_type.notna() | ctrl.mult_type.notna(); ctrl['f_res'] = ctrl.res_type.notna()
ctrl['f_any'] = ctrl[['acc_type','orb_type','res_type','mult_type']].notna().any(axis=1)
ctrl.to_parquet('../work/controls.parquet', index=False); h.to_parquet('../work/hosts_plx.parquet', index=False)
print('written; no host-vs-control rates computed here')
