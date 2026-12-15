import sys,os,json; sys.path.insert(0,'../src')
import epochfit as ef, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
out='../work/blind_results.jsonl'
done=set()
if os.path.exists(out):
    for l in open(out): done.add(json.loads(l)['sid'])
ids=[int(x) for x in open(sys.argv[1]).read().split()]
role={}
c=pd.read_csv('../work/blind_controls.csv')
for a,b in zip(c.host_sid,c.ctrl_sid): role[a]='host'; role[b]='control'
with open(out,'a') as fo:
    for sid in ids:
        if sid in done or not os.path.exists(f'../raw/epoch/{sid}.vot'): continue
        try:
            D=ef.load(sid)
            if len(D['w'])<20: raise ValueError('few transits')
            r=ef.blind(D)
            r={k:(v.tolist() if isinstance(v,np.ndarray) else (float(v) if isinstance(v,(np.floating,)) else v)) for k,v in r.items()}
        except Exception as e: r=dict(error=str(e)[:200])
        r['sid']=sid; r['role']=role.get(sid,'other'); fo.write(json.dumps(r)+'\n'); fo.flush()
