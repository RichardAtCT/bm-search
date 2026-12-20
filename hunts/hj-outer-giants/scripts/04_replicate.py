"""Exploratory (pre-prereg) replication of the census 1:1 (G, log d, BP-RP) HJ vs small-planet comparison."""
import pandas as pd, numpy as np
from scipy.stats import fisher_exact
from scipy.spatial import cKDTree
h = pd.read_parquet('../work/hosts.parquet')
h = h[h.sy_dist.notna() & h.phot_g_mean_mag.notna() & h.bp_rp.notna()].copy()
h['logd'] = np.log10(h.sy_dist)
def match(a, b, cols, scale, seed=0, k=1):
    """greedy nearest-neighbour matching without replacement in scaled space, random order"""
    rng = np.random.default_rng(seed); A = a.sample(frac=1, random_state=seed)
    X = b[cols].values / scale; used = np.zeros(len(b), bool); tree = cKDTree(X); pairs = []
    for i, r in A.iterrows():
        d, j = tree.query(r[cols].values / scale, k=min(60, len(b)))
        got = 0
        for dd, jj in zip(d, j):
            if not used[jj] and dd < 1.0:
                used[jj] = True; pairs.append((i, b.index[jj])); got += 1
                if got == k: break
    return pairs
cols = ['phot_g_mean_mag', 'logd', 'bp_rp']; scale = np.array([0.5, 0.1, 0.1])
hj, sp = h[h.cls=='HJ'], h[h.cls=='SP']
res = []
for seed in range(20):
    p = match(hj, sp, cols, scale, seed)
    ia = [x for x,_ in p]; ib = [y for _,y in p]
    for f in ['f_acc','f_orb','f_res','f_any']:
        a, b = h.loc[ia, f].sum(), h.loc[ib, f].sum(); n = len(p)
        res.append((seed, f, n, a, b, fisher_exact([[a, n-a],[b, n-b]], 'greater')[1]))
r = pd.DataFrame(res, columns=['seed','flag','n','hj','sp','p'])
print(r.groupby('flag')[['n','hj','sp','p']].median())
p = match(hj, sp, cols, scale, 0); ib=[y for _,y in p]; ia=[x for x,_ in p]
print('SP matched survey mix', h.loc[ib].survey.value_counts().to_dict())
print('HJ matched survey mix', h.loc[ia].survey.value_counts().to_dict())
print('med ecl_lat |b|', h.loc[ia].ecl_lat.abs().median(), h.loc[ib].ecl_lat.abs().median())
print('med vis periods', h.loc[ia].visibility_periods_used.median(), h.loc[ib].visibility_periods_used.median())
print('med teff, mass', h.loc[ia][['st_teff','st_mass','st_met']].median().values, h.loc[ib][['st_teff','st_mass','st_met']].median().values)
