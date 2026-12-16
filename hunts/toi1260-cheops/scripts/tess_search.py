import numpy as np, glob
from astropy.io import fits
T=[];F=[];S=[]
for f in sorted(glob.glob('lc/mastDownload/TESS/*/*_lc.fits')):
    h=fits.open(f); d=h[1].data; sec=h[0].header['SECTOR']
    m=(d['QUALITY']==0)&np.isfinite(d['PDCSAP_FLUX'])&np.isfinite(d['TIME'])
    t=d['TIME'][m]; fl=d['PDCSAP_FLUX'][m]/np.nanmedian(d['PDCSAP_FLUX'][m])
    # also SAP for check
    T.append(t);F.append(fl);S.append(np.full(len(t),sec))
    print('S%d %.2f-%.2f BTJD n=%d rms(2min) %.0f ppm'%(sec,t.min(),t.max(),len(t),1e6*np.std(np.diff(fl))/np.sqrt(2)))
t=np.concatenate(T);f=np.concatenate(F);s=np.concatenate(S)
# running median detrend 2.5 d window
def runmed(t,f,w):
    out=np.empty_like(f)
    for i in range(len(t)):
        j0=np.searchsorted(t,t[i]-w/2); j1=np.searchsorted(t,t[i]+w/2); out[i]=np.median(f[j0:j1])
    return out
o=np.argsort(t); t,f,s=t[o],f[o],s[o]
fd=np.empty_like(f)
for sec in np.unique(s):
    m=s==sec; fd[m]=f[m]/runmed(t[m],f[m],2.5)
np.save('tess_detr.npy',np.vstack([t,f,fd,s]))
# box search
res=[]
for wh in (3,6,10,14,18):
    w=wh/24
    grid=np.arange(t.min(),t.max(),0.02)
    for tc in grid:
        m=np.abs(t-tc)<w/2
        if m.sum()<0.6*w/(2/1440): continue
        res.append((tc,wh,1-np.mean(fd[m]),1-np.mean(f[m]),m.sum()))
res=np.array(res)
sig=np.std(fd)
for wh in (3,6,10,14,18):
    r=res[res[:,1]==wh]; k=np.argsort(-r[:,2])[:3]
    print('width %dh: top dips (BTJD, depth detr ppm, depth raw ppm):'%wh,[(round(x[0],2),int(1e6*x[2]),int(1e6*x[3])) for x in r[k]])
print('point rms ppm',int(1e6*sig))
