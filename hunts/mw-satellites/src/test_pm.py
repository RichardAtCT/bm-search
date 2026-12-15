import sys; sys.path.insert(0,'/tmp/mws/src')
import numpy as np, pandas as pd
from iso import FastIso; from gaiapm import *
ls=pd.read_parquet('/tmp/mws/data/raw/test_ret2.parquet'); ls=ls[np.isfinite(ls.g)&np.isfinite(ls.r)]
F=FastIso(); ra,dec,dm=53.9493,-54.0466,17.5
gr=(ls.g-ls.r).values; sg=1.0857*np.hypot(1/ls.snr_g,1/ls.snr_r).values
ga=gaia_cone(ra,dec,0.75)
rng=np.random.default_rng(0)
for dmx in [17.0,17.5,18.0,19.0]:
    m=F.select(ls.g.values,gr,sg,dmx)&(ls.g.values<21.5)
    M=match(ls[m],ga); print(dmx,len(M), pm_test(M,ra,dec,dmx,0.1))
# null: offset positions within the same cone
for k in range(5):
    r0=ra+rng.uniform(-.4,.4)/np.cos(np.radians(dec)); d0=dec+rng.uniform(-.4,.4)
    m=F.select(ls.g.values,gr,sg,17.5)&(ls.g.values<21.5); M=match(ls[m],ga); print('null',pm_test(M,r0,d0,17.5,0.1))
