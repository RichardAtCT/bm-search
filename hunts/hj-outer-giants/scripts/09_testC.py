"""Test C of prereg/audit.md: dlnL(9p jerk) - lnL(5p) from our own epoch fit, hosts (G<=13, d<=400 pc) vs their first control.
Run with `fit` to fit every available epoch file (resumable), then `stats` for the comparison."""
import sys, os, json, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
sys.path.insert(0, '../src'); os.chdir('..')
import epochfit as ef
OUT = 'work/testC_fits.jsonl'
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
    ids = [int(x) for x in open(sys.argv[2]).read().split()]; fit_all(ids)
