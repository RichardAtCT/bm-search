import numpy as np
from astropy.time import Time
JD0=2457936.875
tt=np.sort(np.load('tess_good_times.npy'))+2457000
def covered(x,margin=0.15):
    i=np.clip(np.searchsorted(tt,x),1,len(tt)-1)
    return np.minimum(np.abs(tt[i]-x),np.abs(tt[i-1]-x))<margin
def kepinv(fc,ec):
    Ec=2*np.arctan(np.sqrt((1-ec)/(1+ec))*np.tan(fc/2)); return np.mod(Ec-ec*np.sin(Ec),2*np.pi)
def kep(M,ec):
    E=M.copy()
    for _ in range(80): E-=(E-ec*np.sin(E)-M)/(1-ec*np.cos(E))
    return 2*np.arctan2(np.sqrt(1+ec)*np.sin(E/2),np.sqrt(1-ec)*np.cos(E/2))
rng=np.random.default_rng(7); N=400000
P=rng.normal(1595.146,194.95,N); tp=JD0+rng.normal(-77.404,55.674,N); ec=np.clip(rng.normal(0.5688,0.1712,N),0,0.9)
om=np.radians(rng.normal(201.752,18.002,N)); a0=rng.normal(0.13029,0.01402,N); inc=np.radians(rng.normal(88.123,4.02,N))
K=2*np.pi*(a0/13.572*1.496e11)*np.abs(np.sin(inc))/(P*86400*np.sqrt(1-ec**2))
# RV-trend weight, omega+180 branch (star omega for RV)
oms=om+np.pi
v=[K*(np.cos(kep(2*np.pi*(T-tp)/P,ec)+oms)+ec*np.cos(oms)) for T in (2458863,2459014)]
sl=(v[1]-v[0])/(151/365.25); w=np.exp(-0.5*((sl-30)/8)**2)
t1=tp+kepinv(np.pi/2-oms,ec)/(2*np.pi)*P
times=np.array([t1+n*P for n in range(-2,5)])
hit=np.zeros(N,bool)
for x in times: hit|=covered(x)
print('fraction of (transiting) draws excluded by TESS 2-min data: %.3f'%((w*hit).sum()/w.sum()))
now=Time('2026-12-16').jd
nxt=np.where(times>now,times,np.inf).min(0)
ok=~hit
wq=w*ok
def wq_(x,ws,q):
    o=np.argsort(x); c=np.cumsum(ws[o])/ws.sum(); return x[o][np.searchsorted(c,q)]
print('next transit after today, conditioned on TESS non-detection:',[Time(wq_(nxt,wq,q),format='jd').iso[:10] for q in (0.05,0.16,0.5,0.84,0.95)])
prev=np.where(times<=now,times,-np.inf).max(0)
# fraction whose last transit fell 2024-03..2026-12 (unobserved gap), next in 2027, etc.
for lo,hi in (('2026-12-16','2027-06-30'),('2027-07-01','2027-12-31'),('2028-01-01','2030-12-31')):
    m=(nxt>=Time(lo).jd)&(nxt<Time(hi).jd); print(' next transit in %s..%s: %.2f'%(lo,hi,(wq*m).sum()/wq.sum()))
# window width needed to catch 50%/90% of mass
x=nxt[np.isfinite(nxt)]; ww=wq[np.isfinite(nxt)]
med=wq_(x,ww,0.5)
for frac in (0.5,0.9):
    lo=wq_(x,ww,0.5-frac/2); hi=wq_(x,ww,0.5+frac/2); print(' central %d%% interval width: %.0f days'%(frac*100,hi-lo))
# densest 10-day window probability (how much a CHEOPS-sized stare catches)
o=np.argsort(x); xs=x[o]; cs=np.concatenate([[0],np.cumsum(ww[o])])/ww.sum()
best=0
for L in (8,30):
    j=np.searchsorted(xs,xs+L); pmax=(cs[j]-cs[np.arange(len(xs))]).max(); print(' best %d-day window catches %.3f of next-transit mass'%(L,pmax))
# approx future TESS sectors 119,120,126 (dates approx from 27.33 d cadence after S74 start)
s74=2460312.37
for sec in (119,120,126):
    a=s74+(sec-74)*27.33; b=a+27; m=(nxt>a)&(nxt<b)
    print(' S%d ~%s..%s catches %.3f'%(sec,Time(a,format='jd').iso[:10],Time(b,format='jd').iso[:10],(wq*m).sum()/wq.sum()))
