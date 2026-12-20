"""EXPLORATORY (not preregistered): Test C at lower dlnL thresholds, because the frozen thresholds (99th/95th pct of controls,
dlnL 183/100) sit in the tail of field binaries that transit hosts almost never are."""
import json,pandas as pd,numpy as np
from scipy.stats import fisher_exact, mannwhitneyu
f=pd.DataFrame([json.loads(l) for l in open('work/testC_fits.jsonl')]).drop_duplicates('sid')
s=f.set_index('sid').dlnL_jerk
p=pd.read_csv('work/testC_pairs.csv'); h=pd.read_parquet('work/hosts_plx.parquet')
p=p.merge(h[['sid','cls','survey']],left_on='host_sid',right_on='sid'); p['h']=p.host_sid.map(s); p['c']=p.source_id.map(s); p=p.dropna(subset=['h','c'])
print(p.groupby('cls')[['h','c']].describe(percentiles=[.5,.9,.95,.99]).T.round(1).to_string())
out={}
for t in [5,10,20,40]:
    hj,sp=p[p.cls=='HJ'],p[p.cls=='SP']; a,b=int((hj.h>t).sum()),int((sp.h>t).sum())
    out[t]=dict(hj=f'{a}/{len(hj)}',hj_ctrl=int((hj.c>t).sum()),sp=f'{b}/{len(sp)}',sp_ctrl=int((sp.c>t).sum()),p_hj_more=fisher_exact([[a,len(hj)-a],[b,len(sp)-b]],'greater')[1])
    for sv in ['TESS']:
        x,y=hj[hj.survey==sv],sp[sp.survey==sv]; out[t][sv]=f'HJ {(x.h>t).sum()}/{len(x)} SP {(y.h>t).sum()}/{len(y)}'
print(pd.DataFrame(out).T.to_string()); print(mannwhitneyu(p[p.cls=='HJ'].h,p[p.cls=='SP'].h,alternative='greater'))
json.dump({str(k):v for k,v in out.items()},open('out/testC_explore.json','w'),indent=1,default=str)
