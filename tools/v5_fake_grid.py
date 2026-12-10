import sys,warnings,os; warnings.filterwarnings('ignore'); sys.path.insert(0,'src')
import shift_stack as S, numpy as np, pandas as pd
rng=np.random.default_rng(int(sys.argv[3]))
ra,dec=float(sys.argv[1]),float(sys.argv[2])
out='/tmp/fakegrid.csv'
ep0=S.build_epochs(ra,dec)
tr,best=S.search(ep0,pm_max=2.0,pm_step=0.1,pm_min=0.2)
rows=[dict(kind='blank',ra=ra,dec=dec,best_snr=best[0])]
for rep in range(2):
  for mag in [15.0,15.5,16.0,16.5]:
    for pm in [0.3,0.6,1.2]:
        ang=rng.uniform(0,2*np.pi); pmra,pmdec=pm*np.cos(ang),pm*np.sin(ang); ox,oy=rng.uniform(-10,10,2)
        ep=S.inject_epochs(ep0,[dict(dx_arcsec=ox,dy_arcsec=oy,pmra=pmra,pmdec=pmdec,mag=mag)])
        tr,best=S.search(ep,pm_max=2.0,pm_step=0.1,pm_min=0.2)
        b=tr.loc[tr.snr.idxmax()]
        hit=bool(np.hypot(b.dx_arcsec-ox,b.dy_arcsec-oy)<4 and np.hypot(b.pmra-pmra,b.pmdec-pmdec)<0.3)
        rows.append(dict(kind='fake',ra=ra,dec=dec,mag=mag,pm=pm,best_snr=b.snr,hit=hit))
pd.DataFrame(rows).to_csv(out,mode='a',header=not os.path.exists(out),index=False)
print(pd.DataFrame(rows).groupby(['mag']).hit.mean() if len(rows)>1 else '', best[0])
