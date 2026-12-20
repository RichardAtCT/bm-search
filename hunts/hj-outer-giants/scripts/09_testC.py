"""Test C of prereg/audit.md: dlnL(9p jerk) - lnL(5p) from our own epoch fit, hosts (G<=13, d<=400 pc) vs their first control.
Run with `fit` to fit every available epoch file (resumable), then `stats` for the comparison."""
import sys, os, json, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__)); ARGS = [os.path.abspath(a) for a in sys.argv[2:]]
sys.path.insert(0, os.path.join(HERE, '../src')); os.chdir(os.path.join(HERE, '..'))
import epochfit as ef
OUT = os.environ.get("OUT", "work/testC_fits.jsonl")
def fit_all(ids):
    done = set()
    if os.path.exists(OUT): done = {json.loads(l)['sid'] for l in open(OUT)}
    with open(OUT, 'a') as fo:
        for sid in ids:
            if sid in done or not os.path.exists(f'raw/epoch/{sid}.vot'): continue
            try:
                D = ef.load(sid)
                if len(D['w']) < 20: raise ValueError('few transits')
                D, nclip = ef.clip_transits(D)
                fS = ef.jitter_fit(ef.base(D), D['w'], D['sig']); fA = ef.jitter_fit(ef.base(D, 2), D['w'], D['sig']); fJ = ef.jitter_fit(ef.base(D, 4), D['w'], D['sig'])
                h = len(D['w']) // 2; o = np.argsort(D['jd']); halves = []
                for part in (o[:h], o[h:]):
                    Dp = {k: (v[part] if isinstance(v, np.ndarray) and len(v) == len(o) else v) for k, v in D.items()}
                    halves.append(ef.jitter_fit(ef.base(Dp, 2), Dp['w'], Dp['sig'])['x'][5:7].tolist())
                r = dict(n=len(D['w']), nclip=nclip, dlnL_acc=fA['ll'] - fS['ll'], dlnL_jerk=fJ['ll'] - fS['ll'], jitS=fS['jit'],
                         acc=fA['x'][5:7].tolist(), acc_err=np.sqrt(np.diag(fA['cov'])[5:7]).tolist(), acc_halves=halves)
            except Exception as e: r = dict(error=str(e)[:200])
            r['sid'] = int(sid); fo.write(json.dumps(r) + '\n'); fo.flush()
if sys.argv[1] == 'fit':
    ids = [int(x) for x in open(ARGS[0]).read().split()]; fit_all(ids)
if sys.argv[1] == 'stats':
    from scipy.stats import fisher_exact
    fits = pd.DataFrame([json.loads(l) for l in open(OUT)]); fits = fits[fits.get('error').isna()] if 'error' in fits else fits
    pairs = pd.read_csv('work/testC_pairs.csv'); h = pd.read_parquet('work/hosts_plx.parquet')
    pairs = pairs.merge(h[['sid','cls']], left_on='host_sid', right_on='sid')
    s = fits.drop_duplicates('sid').set_index('sid').dlnL_jerk
    pairs['h'] = pairs.host_sid.map(s); pairs['c'] = pairs.source_id.map(s); pairs = pairs.dropna(subset=['h','c'])
    res = {'n_pairs': pairs.groupby('cls').size().to_dict()}
    for q in (99, 95):
        thr = np.percentile(pairs.c, q); res[f'thr{q}'] = thr
        for cls, d in pairs.groupby('cls'):
            a, b, n = int((d.h > thr).sum()), int((d.c > thr).sum()), len(d)
            res[f'p{q}/{cls}'] = dict(n=n, hosts_above=a, ctrl_above=b, p_host_more=fisher_exact([[a,n-a],[b,n-b]],'greater')[1], p_host_less=fisher_exact([[a,n-a],[b,n-b]],'less')[1])
        hj, sp = pairs[pairs.cls=='HJ'], pairs[pairs.cls=='SP']
        a, b = int((hj.h > thr).sum()), int((sp.h > thr).sum())
        res[f'p{q}/HJ_vs_SP_hosts'] = dict(hj=f'{a}/{len(hj)}', sp=f'{b}/{len(sp)}', p_hj_more=fisher_exact([[a,len(hj)-a],[b,len(sp)-b]],'greater')[1])
    json.dump(res, open('out/testC.json','w'), indent=1, default=float); print(json.dumps(res, indent=1, default=float))
