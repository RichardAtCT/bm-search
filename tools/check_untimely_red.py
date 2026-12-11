# Known faint T (W2 15.5-16.5, pm>=0.1) in fields with untimely_red: compare ut S/N vs CatWISE S/N; and false-positive pool
import os,sys,glob; os.environ['BM_FIELDS']='config/fields_v5.yaml'; sys.path.insert(0,'src')
import numpy as np, pandas as pd, common as C, truth as T
from select_candidates import load_xmatch, add_derived
cfg=C.load_pipeline_config(); refs=T.load_refs(cfg)
fields=[p.split('/')[-2] for p in glob.glob('data/derived/*/untimely_red.parquet')]
rows=[]; pool=[]
for fn in fields:
    f=C.get_field(fn); xm=add_derived(load_xmatch(C.derived_dir(fn), red=True), cfg['cuts'])
    from select_candidates import apply_cuts
    d=apply_cuts(xm.copy(), dict(cfg['cuts'], w2_max_cold=16.5))
    known,_=T.score(f, cfg, refs, d)
    w2=pd.to_numeric(known.limit_w2_mag,errors='coerce'); pm=pd.to_numeric(known.limit_pm_arcsec_yr,errors='coerce')
    m=(w2>15.5)&(w2<=16.5)&(pm>=0.1)&known.spt_class.astype(str).isin(['T','Y'])
    k=known[m].assign(field=fn)
    k['catwise_source_id']=k.catwise_source_id.astype(str).str.strip()
    j=k.merge(d[['source_id','w2mpro','pm_snr','ut_pm_arcsec_yr','ut_pm_snr','ut_n_epochs','failed_cuts']], left_on='catwise_source_id', right_on='source_id', how='left')
    rows.append(j[['field','ref_name','spt','limit_w2_mag','limit_pm_arcsec_yr','pm_snr','ut_pm_arcsec_yr','ut_pm_snr','ut_n_epochs','failed_cuts','recovered']])
    cold=((d.w1w2>=1.2)|d.w1mpro.isna())&(d.w2mpro>15.5)&(d.w2mpro<=16.5)
    for s in [3,4,5]:
        pool.append((fn,s,int((cold&(d.ut_pm_arcsec_yr>=0.1)&(d.ut_pm_snr>=s)&(d.ut_n_epochs>=8)).sum()), int(cold.sum())))
R=pd.concat(rows); print(R.to_string()); R.to_csv("out/training/untimely_red_check.csv", index=False)
for s in [3,4,5]:
    print('ut S/N>=',s,': known faint T passing', int(((R.ut_pm_snr>=s)&(R.ut_pm_arcsec_yr>=0.1)).sum()),'/',len(R), '| catwise S/N>=',s, int((R.pm_snr>=s).sum()))
P=pd.DataFrame(pool,columns=['field','snr','n_pass','n_cold']); print(P.groupby('snr')[['n_pass','n_cold']].sum())
