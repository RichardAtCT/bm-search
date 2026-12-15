import sys; sys.path.insert(0,'/tmp/mws/src')
import numpy as np, pandas as pd, time
from iso import FastIso; from gaiapm import *
ls=pd.read_parquet('/tmp/mws/data/raw/test_ret2.parquet'); ls=ls[np.isfinite(ls.g)&np.isfinite(ls.r)]
F=FastIso(); ra,dec,dm=53.9493,-54.0466,17.5
gr=(ls.g-ls.r).values; sg=1.0857*np.hypot(1/ls.snr_g,1/ls.snr_r).values
ga=gaia_cone(ra,dec,0.75)
m=F.select(ls.g.values,gr,sg,dm)&(ls.g.values<21.8)
M=match(ls[m],ga); t=time.time(); print(aperture_test(M,ra,dec,dm,6/60), time.time()-t)
# no-CMD version for comparison: all Gaia sources
G=ga.copy(); t=time.time(); print('noCMD', aperture_test(G,ra,dec,dm,6/60))
