import sys; sys.path.insert(0,'/tmp/mws/src')
import numpy as np, pandas as pd, time
from iso import IsoSelector; from mfilter import *
d=pd.read_parquet('/tmp/mws/data/raw/test_ret2.parquet')
d=d[(d.maskbits & (2|2048|4096|8192))==0]
d=d[np.isfinite(d.g)&np.isfinite(d.r)]
sel=IsoSelector(); ra0,dec0=54.39,-54.33
x,y=tangent(d.ra.values,d.dec.values,ra0,dec0); G=Grid(ra0,dec0,1.0,0.01)
cov=coverage_map(G,x,y)
gr=(d.g-d.r).values; sig=1.0857*np.hypot(1/d.snr_g,1/d.snr_r).values
for glim in [23.5]:
  for dm in [17.0,17.5,18.0]:
    t=time.time(); m=sel.select(d.g.values,gr,sig,dm)&(d.g.values<glim)
    H=G.hist(x[m],y[m])
    for rap in [1.5,3,6]:
        s,n,lam=significance_map(H,cov,rap/60/0.01,15/60/0.01,30/60/0.01)
        iy,ix=np.unravel_index(np.nanargmax(s),s.shape); cx,cy=G.cell_xy(iy,ix); ra,de=untangent(cx,cy,ra0,dec0)
        print(f"glim {glim} dm {dm} rap {rap}' N={m.sum()} max sig {np.nanmax(s):.1f} at {ra:.3f},{de:.3f} n={n[iy,ix]:.0f} lam={lam[iy,ix]:.1f} {time.time()-t:.1f}s")
