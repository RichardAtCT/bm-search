import numpy as np
from astropy.timeseries import BoxLeastSquares
t,f,fd,s=np.load('tess_detr.npy')
keep=np.ones(len(t),bool); eph=[]
for lo,hi in ((3.0,3.3),(7.3,7.7),(16.4,16.8)):
    bls=BoxLeastSquares(t[keep],fd[keep]); P=np.linspace(lo,hi,20000)
    r=bls.power(P,[0.06,0.08,0.1]); k=np.argmax(r.power)
    Pb,t0,dur,dep=r.period[k],r.transit_time[k],r.duration[k],r.depth[k]
    eph.append((Pb,t0,dur,dep)); print('P %.5f t0 %.4f dur %.3f depth %.0f ppm snr %.1f'%(Pb,t0,dur,dep*1e6,r.depth_snr[k]))
    ph=((t-t0+0.5*Pb)%Pb)-0.5*Pb; keep&=np.abs(ph)>dur
fm=fd[keep]; tm=t[keep]
res=[]
for wh in (3,6,10,14,18):
    w=wh/24
    for tc in np.arange(tm.min(),tm.max(),0.02):
        m=np.abs(tm-tc)<w/2
        if m.sum()<0.6*w/(2/1440): continue
        res.append((tc,wh,1-fm[m].mean(),m.sum()))
res=np.array(res); sig=np.std(fm)
for wh in (3,6,10,14,18):
    r=res[res[:,1]==wh]; k=np.argsort(-r[:,2])[:3]
    print('masked width %dh top dips:'%wh,[(round(x[0],2),int(1e6*x[2]),round(x[2]/(sig/np.sqrt(x[3])),1)) for x in r[k]])
# injection: 1.1 RJ (depth ~2.6%), 0.3 grazing cases -> min detectable depth at 8h: 
print('6h box noise ppm %.0f; 5-sigma (white) %.0f ppm; empirical 99.9 pct of 10h box depths %.0f ppm'%(sig/np.sqrt(180)*1e6,5e6*sig/np.sqrt(180),1e6*np.percentile(res[res[:,1]==10][:,2],99.9)))
np.save('tess_good_times.npy',t)
