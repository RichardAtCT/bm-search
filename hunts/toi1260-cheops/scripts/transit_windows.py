import numpy as np, json
JD0=2457936.875  # Gaia DR4 reference epoch J2017.5
d=json.load(open('/mnt/project-files/bm-search/dr4-known-hosts/out/toi1260_plot.json'))
dat=np.array(d['data']); t=dat[:,0]+2459000; rv=dat[:,1]; e=dat[:,2]
print('HARPS-N window JD %.0f-%.0f'%(t.min(),t.max()))
sols={'Orbital':dict(P=(1595.146,194.95),tp=(-77.404,55.674),e=(0.5688,0.1712),om=(201.752,18.002),i=(88.123,4.020),a0=(0.13029,0.01402)),
      'OrbitalAlternative':dict(P=(1584.777,163.87),tp=(-78.932,185.69),e=(0.5611,0.1602),om=(200.967,14.605),i=(87.952,3.540),a0=(0.12999,0.01233))}
plx=13.572; Mstar=0.66; Rstar=0.672  # Georgieva+2021 K6V
def kep(M,ec):
    E=M.copy()
    for _ in range(80): E-=(E-ec*np.sin(E)-M)/(1-ec*np.cos(E))
    return 2*np.arctan2(np.sqrt(1+ec)*np.sin(E/2),np.sqrt(1-ec)*np.cos(E/2))
rng=np.random.default_rng(1); N=200000
out={}
for name,s in sols.items():
    P=rng.normal(*s['P'],N); tp=JD0+rng.normal(*s['tp'],N); ec=np.clip(rng.normal(*s['e'],N),0,0.9)
    om=np.radians(rng.normal(*s['om'],N)); inc=np.radians(rng.normal(*s['i'],N)); a0=rng.normal(*s['a0'],N)
    a1=a0/plx*1.495978707e11; K=2*np.pi*a1*np.abs(np.sin(inc))/(P*86400*np.sqrt(1-ec**2))
    # slope of RV over HARPS window for omega as given (sgn=+1) and flipped
    tt=np.array([t.min(),t.max()])
    res={}
    for sgn,lab in ((1,'omega_as_given'),(-1,'omega+180')):
        v=[]
        for T in tt:
            f=kep(2*np.pi*(T-tp)/P,ec); v.append(sgn*K*(np.cos(f+om)+ec*np.cos(om)))
        slope=(v[1]-v[0])/((tt[1]-tt[0])/365.25)
        res[lab]=slope
        print(name,lab,'pred slope m/s/yr median %.1f 16-84 %.1f..%.1f  frac>0 %.2f'%(np.median(slope),*np.percentile(slope,[16,84]),np.mean(slope>0)))
    # observed slope +26+-4 (36+-4 decorrelated): weight draws
    for lab,sgn in (('omega_as_given',1),('omega+180',-1)):
        w=np.exp(-0.5*((res[lab]-30)/8)**2)  # loose: 30+-8 covers both estimates
        print('  evidence weight',lab,'%.4f'%w.mean())
    # choose sign by evidence; star omega (RV convention)
    wA=np.exp(-0.5*((res['omega_as_given']-30)/8)**2); wB=np.exp(-0.5*((res['omega+180']-30)/8)**2)
    omstar=np.where(rng.random(N)<wA/(wA+wB),om,om+np.pi)  # mixture
    # better: importance-weight on chosen branch
    pick=np.where(rng.random(N)<wA/(wA+wB+1e-300),0,1); omstar=np.where(pick==0,om,om+np.pi); w=np.where(pick==0,wA,wB)
    # transit: f = pi/2 - omstar ; eclipse (planet behind): f = 3pi/2 - omstar
    def ttime(fc):
        Ec=2*np.arctan(np.sqrt((1-ec)/(1+ec))*np.tan(fc/2)); Mc=Ec-ec*np.sin(Ec)
        return tp+np.mod(Mc,2*np.pi)/(2*np.pi)*P
    for lab,fc in (('transit',np.pi/2-omstar),('occultation',3*np.pi/2-omstar)):
        t1=ttime(fc)
        # list conjunctions 2018..2030
        for n in range(-2,6):
            tn=t1+n*P
            # weighted quantiles
            m=(tn>2458000)&(tn<2463000)
            if m.mean()<0.3: continue
            o=np.argsort(tn); cw=np.cumsum(w[o])/w.sum()
            q=[tn[o][np.searchsorted(cw,x)] for x in (0.16,0.5,0.84)]
            from astropy.time import Time
            print('   %s n=%d: median %s  68%%: %s .. %s (width %.0f d)'%(lab,n,*[Time(x,format='jd').iso[:10] for x in q],q[2]-q[0]))
    # transit probability given inclination posterior and impact parameter
    r_au=None
    aAU=(Mstar*(P/365.25)**2)**(1/3)
    f=np.pi/2-omstar; r=aAU*(1-ec**2)/(1+ec*np.cos(f))
    b=r*1.495978707e11*np.abs(np.cos(inc))/(Rstar*6.957e8)
    Rp=1.1*0.10045*6.957e8  # 1.1 RJup
    tr=b<1+Rp/(Rstar*6.957e8)
    print('  P(transit | DR4 i posterior, Gaussian) = %.3f (weighted %.3f)'%(tr.mean(),(tr*w).sum()/w.sum()))
    geo=(Rstar*6.957e8*1.1)/(r*1.495978707e11)
    print('  geometric prior (random i) at conjunction = %.4f'%np.median(geo))
    dur=(P*86400/np.pi)*np.arcsin(np.minimum(1,Rstar*6.957e8/(aAU*1.495978707e11)))*np.sqrt(1-ec**2)/(1+ec*np.sin(omstar))/3600
    print('  central transit duration h median %.1f 16-84 %.1f..%.1f'%(np.median(dur),*np.percentile(dur,[16,84])))
    print('  conjunction distance AU median %.2f; a AU %.2f'%(np.median(r),np.median(aAU)))
