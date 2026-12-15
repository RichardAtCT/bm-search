import json, pandas as pd, numpy as np
d=pd.DataFrame([json.loads(l) for l in open('blind_results.jsonl')])
if 'error' in d: print('errors',d.error.notna().sum()); d=d[d.error.isna()]
nss=set(pd.read_csv('controls_with_nss.csv').source_id)
d['stat']=np.maximum(d.dlnL_orb-8,d.dlnL_jerk-4)
d['ctrl_nss']=d.sid.isin(nss)
C=d[(d.role=='control')&~d.ctrl_nss]; Craw=d[d.role=='control']; H=d[d.role=='host']
thr=np.percentile(C.stat,99); thr_raw=np.percentile(Craw.stat,99)
print('hosts',len(H),'controls(nonNSS)',len(C),'controls(all)',len(Craw))
for q in (50,90,95,99): print(q, 'ctrl',round(np.percentile(C.stat,q),1),'host',round(np.percentile(H.stat,q),1))
print('threshold (99% non-NSS controls)',round(thr,1),' raw-control 99%',round(thr_raw,1))
print('hosts above thr',(H.stat>thr).sum(),' controls above thr',(C.stat>thr).sum())
for k in (10,20,40): print('stat>',k,'hosts',(H.stat>k).mean().round(3),'ctrl',(C.stat>k).mean().round(3))
d.to_csv('blind_table.csv',index=False)
h=pd.read_csv('hosts.csv',dtype={'sid':'int64'}).set_index('sid')
L=H[H.stat>thr].copy(); L['host']=L.sid.map(h.host); L['known_P']=L.sid.map(h.known_periods); L['methods']=L.sid.map(h.methods)
pd.set_option('display.width',250)
print(L.sort_values('stat',ascending=False)[['host','methods','G','plx','n','stat','dlnL_orb','dlnL_acc','dlnL_jerk','P','e','a0','inc','jitS','known_P']].round(3).to_string())
