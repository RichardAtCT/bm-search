import pandas as pd, glob, os, numpy as np, subprocess
fs=[f for f in glob.glob('/tmp/mws/out/cands_pm_*.csv')+['/tmp/mws/out/cands_pm.csv'] if 'all' not in f and os.path.exists(f) and os.path.getsize(f)>10]
c=pd.concat([pd.read_csv(f) for f in fs]).drop_duplicates(['ra','dec'])
c['pass']=(c.p_sel<=0.01)&(c.p_grp<=0.01)&(c.n_grp>=4)
c.to_csv('/tmp/mws/out/cands_pm_all.csv',index=False)
P=c[c['pass']]
done=pd.read_csv('/tmp/mws/out/vet.csv') if os.path.exists('/tmp/mws/out/vet.csv') else pd.DataFrame(columns=['ra','dec'])
new=P[~P.set_index(['ra','dec']).index.isin(done.set_index(['ra','dec']).index)]
print(len(c),'tested',len(P),'pass',len(new),'to vet')
if len(new):
    new.to_csv('/tmp/mws/out/vet_new_in.csv',index=False)
    subprocess.run(['python3','/tmp/mws/src/vet.py','/tmp/mws/out/vet_new_in.csv','/tmp/mws/out/vet_new.csv'],stdout=subprocess.DEVNULL)
    v=pd.concat([done,pd.read_csv('/tmp/mws/out/vet_new.csv')]); v.to_csv('/tmp/mws/out/vet.csv',index=False)
