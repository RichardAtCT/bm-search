"""Gaia DR4 epoch-astrometry fitter for known exoplanet hosts (bm-search / Skydex hunt gaia-dr4-known-exoplanet-astrometry).
Model (per transit, AF CCDs combined): w = da*sin(th) + dd*cos(th) + pma*t*sin(th) + pmd*t*cos(th) + plx*pf + orbit.
Approach follows the public skydex independent_fit.py conventions (weighted-median CCD aggregation, Thiele-Innes
linear orbit terms: dRA* = B X + G Y, dDec = A X + F Y)."""
import numpy as np, os
from astropy.io.votable import parse
EP='raw/epoch'
T_REF=2457936.875  # J2017.5 in JD (DR4 reference epoch)

def load(sid):
    fn=f'{EP}/{sid}.vot'
    tab=parse(fn,verify='ignore').get_first_table().to_table()
    out=[]
    for k in range(len(tab)):
        g=lambda col,f=float,fill=np.nan: np.ma.filled(np.ma.asarray(tab[col][k],f),fill)[1:10]
        x,ex,fl,th,tt=g('centroid_pos_al'),g('centroid_pos_error_al'),g('ccd_proc_flags',int,-1),g('scan_pos_angle'),g('obs_time_tcb')
        try: used=np.ma.filled(np.ma.asarray(tab['used_by_agis_al'][k],bool),False)[1:10]
        except Exception: used=np.ones(9,bool)
        m=np.isfinite(x)&np.isfinite(ex)&(ex>0)&used&np.isfinite(tt)
        if m.sum()<4: continue
        med=np.median(x[m]); rs=1.4826*np.median(np.abs(x[m]-med))+1e-6
        m&=np.abs(x-med)<4*rs
        if m.sum()<4: continue
        w=1/ex[m]**2; o=np.argsort(x[m]); xs=x[m][o]; c=np.cumsum(w[o]); xm=xs[np.searchsorted(c,0.5*c[-1])]
        err=max(1.2533*np.sqrt(1/w.sum()),np.std(x[m],ddof=1)/np.sqrt(m.sum()))
        jd=2455197.5+(np.mean(tt[m])+float(tab['obs_time_bary_corr'][k]))/86400e9
        a=np.radians(th[m]); out.append((jd,xm,err,np.arctan2(np.sin(a).mean(),np.cos(a).mean()),float(tab['parallax_factor_al'][k]),float(tab['g_mag'][k]),int(tab['transit_id'][k])))
    d=np.array(out).T
    return dict(jd=d[0],w=d[1],sig=d[2],th=d[3],pf=d[4],g=d[5],tid=d[6].astype(np.int64))

def base(D,nacc=0):
    t=(D['jd']-T_REF)/365.25; s,c=np.sin(D['th']),np.cos(D['th'])
    cols=[s,c,t*s,t*c,D['pf']]
    if nacc>=2: cols+= [0.5*t*t*s,0.5*t*t*c]
    if nacc>=4: cols+= [t**3/6*s,t**3/6*c]
    return np.column_stack(cols)

def kepler_xy(jd,P,e,tp):
    M=2*np.pi*(jd-tp)/P; E=M+e*np.sin(M)
    for _ in range(50): E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return np.cos(E)-e, np.sqrt(1-e*e)*np.sin(E)

def orbit_cols(D,P,e,tp):
    X,Y=kepler_xy(D['jd'],P,e,tp); s,c=np.sin(D['th']),np.cos(D['th'])
    # coefficients A,B,F,G : w_orb = (B X + G Y) s + (A X + F Y) c
    return np.column_stack([X*c, X*s, Y*c, Y*s])  # order A,B,F,G

def wls(M,w,v):
    sw=1/np.sqrt(v); x,*_=np.linalg.lstsq(M*sw[:,None],w*sw,rcond=None); r=w-M@x
    cov=np.linalg.pinv((M*sw[:,None]).T@(M*sw[:,None]))
    return x,r,np.sum(r*r/v),cov

def jitter_fit(M,w,sig,iters=6):
    s=0.0
    for _ in range(iters):
        v=sig**2+s**2; x,r,chi,cov=wls(M,w,v)
        # ML jitter: solve sum(r^2/(v^2)) = sum(1/v)
        lo,hi=0.0,5.0
        f=lambda s2: np.sum(r*r/(sig**2+s2)**2)-np.sum(1/(sig**2+s2))
        if f(0)<=0: s=0.0
        else:
            a,b=0.0,25.0
            for _ in range(60):
                m=(a+b)/2
                if f(m)>0: a=m
                else: b=m
            s=np.sqrt(a)
    v=sig**2+s**2; x,r,chi,cov=wls(M,w,v)
    ll=-0.5*np.sum(r*r/v+np.log(2*np.pi*v))
    return dict(x=x,r=r,chi2=chi,cov=cov,jit=s,ll=ll,n=len(w),k=M.shape[1])

def ti_to_campbell(A,B,F,G):
    u=(A*A+B*B+F*F+G*G)/2; v=A*G-B*F; a0=np.sqrt(u+np.sqrt(max(u*u-v*v,0)))
    wp=np.arctan2(B-F,A+G); wm=np.arctan2(-B-F,A-G); om,Om=(wp+wm)/2,(wp-wm)/2
    if Om<0: Om+=np.pi; om+=np.pi
    inc=np.degrees(np.arccos(np.clip(v/a0**2,-1,1)))
    return a0,np.degrees(om)%360,np.degrees(Om)%360,inc

AU_M=1.495978707e11
def a1sini_au(K_ms,P_d,e):
    return K_ms*P_d*86400*np.sqrt(1-e*e)/(2*np.pi)/AU_M

def campbell_to_ti(a0,om,Om,inc):
    om,Om,inc=np.radians(om),np.radians(Om),np.radians(inc)
    co,so,cO,sO,ci=np.cos(om),np.sin(om),np.cos(Om),np.sin(Om),np.cos(inc)
    return a0*(co*cO-so*sO*ci), a0*(co*sO+so*cO*ci), a0*(-so*cO-co*sO*ci), a0*(-so*sO+co*cO*ci)

def free_ti(D,planets,nacc=0,jit=None):
    """Linear fit: 5-param (+accel) + 4 TI per known planet (P,e,tp from RV). Returns fit dict and per-planet campbell."""
    M0=base(D,nacc); cols=[M0]
    for p in planets: cols.append(orbit_cols(D,p['P'],p['e'],p['tp']))
    M=np.column_stack(cols)
    f0=jitter_fit(M0,D['w'],D['sig']); f1=jitter_fit(M,D['w'],D['sig'])
    # delta chi2 at common jitter (null jitter) for fair significance
    v=D['sig']**2+f1['jit']**2
    _,_,c0,_=wls(M0,D['w'],v); _,_,c1,cov=wls(M,D['w'],v)
    res=[]
    k0=M0.shape[1]
    for j,p in enumerate(planets):
        A,B,F,G=f1['x'][k0+4*j:k0+4*j+4]
        a0,om,Om,inc=ti_to_campbell(A,B,F,G)
        # MC errors
        C=f1['cov'][k0+4*j:k0+4*j+4,k0+4*j:k0+4*j+4]
        S=np.random.default_rng(1).multivariate_normal([A,B,F,G],C,2000)
        cc=np.array([ti_to_campbell(*s) for s in S])
        res.append(dict(a0=a0,a0_lo=np.percentile(cc[:,0],16),a0_hi=np.percentile(cc[:,0],84),om=om,Om=Om,inc=inc,inc_sd=np.std(cc[:,3]),ti=(A,B,F,G)))
    return dict(f0=f0,f1=f1,dchi2=c0-c1,planets=res,M=M)

def constrained_grid(D,planets,target,plx,omega_shift=0.0,nacc=0,ncos=121,nOm=72):
    """Target planet orbit fixed by RV (P,e,tp,omega_rv,K); grid over cos i and Omega; other planets free TI.
    Returns chi2 grid at fixed jitter (from free fit) and posterior over cos i (isotropic prior)."""
    ff=free_ti(D,planets,nacc); jit=ff['f1']['jit']; v=D['sig']**2+jit**2
    others=[p for j,p in enumerate(planets) if j!=target]
    M=np.column_stack([base(D,nacc)]+[orbit_cols(D,p['P'],p['e'],p['tp']) for p in others])
    pt=planets[target]; Xc=orbit_cols(D,pt['P'],pt['e'],pt['tp'])
    a1s=a1sini_au(pt['K'],pt['P'],pt['e'])*plx  # mas, a0*sin i
    cosis=np.linspace(-0.995,0.995,ncos); Oms=np.linspace(0,360,nOm,endpoint=False)
    _,_,chi_none,_=wls(M,D['w'],v)
    grid=np.zeros((ncos,nOm))
    for a,ci in enumerate(cosis):
        inc=np.degrees(np.arccos(ci)); a0=a1s/np.sqrt(1-ci*ci)
        for b,Om in enumerate(Oms):
            A,B,F,G=campbell_to_ti(a0,pt['omega']+omega_shift,Om,inc)
            w2=D['w']-Xc@np.array([A,B,F,G])
            _,_,chi,_=wls(M,w2,v); grid[a,b]=chi
    L=np.exp(-0.5*(grid-grid.min()))
    pc=L.sum(1); pc/=pc.sum()
    return dict(cosi=cosis,Om=Oms,grid=grid,post_cosi=pc,chi_none=chi_none,chi_min=grid.min(),a1sini_mas=a1s,jit=jit,free=ff)

def clip_transits(D,nsig=5):
    f=jitter_fit(base(D),D['w'],D['sig']); z=f['r']/np.sqrt(D['sig']**2+f['jit']**2)
    med=np.median(z); mad=1.4826*np.median(np.abs(z-med))+1e-9
    keep=np.abs(z-med)<nsig*mad
    return {k:(v[keep] if isinstance(v,np.ndarray) and len(v)==len(keep) else v) for k,v in D.items()}, int((~keep).sum())

def blind(D,Pmin=30,Pmax=4000,es=(0.0,0.4,0.7),nph=8):
    D,nclip=clip_transits(D)
    n=len(D['w']); T=(D['jd'].max()-D['jd'].min())
    fS=jitter_fit(base(D),D['w'],D['sig']); fA=jitter_fit(base(D,2),D['w'],D['sig']); fJ=jitter_fit(base(D,4),D['w'],D['sig'])
    # scan at null jitter for speed, then refit best with ML jitter
    v=D['sig']**2+fS['jit']**2; sw=1/np.sqrt(v); M0=base(D)
    freqs=np.arange(1/Pmax,1/Pmin,1/(5*T)); best=(-np.inf,None)
    _,_,chi0,_=wls(M0,D['w'],v)
    s,c=np.sin(D['th']),np.cos(D['th'])
    for f in freqs:
        P=1/f
        for e in es:
            for k in range(nph):
                tp=D['jd'].min()+k/nph*P
                X,Y=kepler_xy(D['jd'],P,e,tp)
                M=np.column_stack([M0,X*c,X*s,Y*c,Y*s])
                x,*_=np.linalg.lstsq(M*sw[:,None],D['w']*sw,rcond=None); r=D['w']-M@x; ch=np.sum(r*r/v)
                if chi0-ch>best[0]: best=(chi0-ch,(P,e,tp))
    P,e,tp=best[1]
    fO=jitter_fit(np.column_stack([M0,orbit_cols(D,P,e,tp)]),D['w'],D['sig'])
    A,B,F,G=fO['x'][5:9]; a0,om,Om,inc=ti_to_campbell(A,B,F,G)
    return dict(n=n,nclip=nclip,T=T,jitS=fS['jit'],dlnL_acc=fA['ll']-fS['ll'],dlnL_jerk=fJ['ll']-fS['ll'],dlnL_orb=fO['ll']-fS['ll'],
                dchi2_scan=best[0],P=P,e=e,tp=tp,a0=a0,inc=inc,Om=Om,om=om,jitO=fO['jit'],
                acc=fA['x'][5:7],acc_err=np.sqrt(np.diag(fA['cov'])[5:7]),plx=fS['x'][4],medsig=float(np.median(D['sig'])),G=float(np.median(D['g'])))

def _resid_op(M,v):
    sw=1/np.sqrt(v); Mw=M*sw[:,None]; Q,_=np.linalg.qr(Mw)
    def R(y):
        y=y*sw[:,None] if y.ndim==2 else y*sw
        return y-Q@(Q.T@y)
    return R

def mass_from_fm(fm,Ms,sini):
    # solve m^3 sin^3 i /(Ms+m)^2 = fm (solar masses)
    m=np.cbrt(fm*Ms**2)/sini
    for _ in range(60): m=np.cbrt(fm*(Ms+m)**2)/sini
    return m

def constrained_rv(D,P,e,K,omega_deg,plx,Ms,tp=None,others=(),nacc=0,ncos=199,nOm=90,nph=36):
    """Target orbit from RV (P,e,K,omega). Tp known (tp) or marginalised over phase. omega and omega+180 both tried.
    others: list of (P,e,tp) for other known planets, fitted with free TI. Returns posterior on cos i, mass percentiles."""
    D,_=clip_transits(D)
    M=np.column_stack([base(D,nacc)]+[orbit_cols(D,*o) for o in others])
    fr=jitter_fit(M,D['w'],D['sig']); v=D['sig']**2+fr['jit']**2
    R=_resid_op(M,v); Rw=R(D['w']); chi_none=np.sum(Rw**2)
    a1s=a1sini_au(K,P,e)*plx
    cosis=np.linspace(-0.995,0.995,ncos); Oms=np.radians(np.linspace(0,360,nOm,endpoint=False))
    tps=[tp] if tp is not None else [D['jd'].min()+k/nph*P for k in range(nph)]
    logL=np.full((len(tps),2,ncos,nOm),-np.inf)
    ci=cosis[:,None]; si=np.sqrt(1-ci**2); a0=a1s/si
    for it,t0 in enumerate(tps):
        RX=R(orbit_cols(D,P,e,t0))
        for io,sh in enumerate((0.0,np.pi)):
            om=np.radians(omega_deg)+sh; co,so=np.cos(om),np.sin(om)
            cO,sO=np.cos(Oms)[None,:],np.sin(Oms)[None,:]
            A=a0*(co*cO-so*sO*ci); B=a0*(co*sO+so*cO*ci); F=a0*(-so*cO-co*sO*ci); G=a0*(-so*sO+co*cO*ci)
            TI=np.stack([A,B,F,G],-1)  # ncos,nOm,4
            pred=np.einsum('nk,abk->abn',RX,TI)
            chi=np.sum((Rw[None,None,:]-pred)**2,-1)
            logL[it,io]=-0.5*chi
    mx=logL.max(); L=np.exp(logL-mx)
    pc=L.sum(axis=(0,1,3)); pc/=pc.sum()
    pabs=pc[:ncos//2+1][::-1].copy(); pabs[:-1]+=pc[ncos//2+1:]  # fold |cos i|
    absc=np.abs(cosis[:ncos//2+1][::-1])
    # mass posterior
    fm=(P*86400)*K**3*(1-e*e)**1.5/(2*np.pi*6.674e-11)/1.989e30
    masses=np.array([mass_from_fm(fm,Ms,np.sqrt(1-c*c)) for c in cosis])*1047.6
    o=np.argsort(masses); cdf=np.cumsum(pc[o])
    q=lambda p: float(masses[o][np.searchsorted(cdf,p)])
    msini=float(mass_from_fm(fm,Ms,1.0)*1047.6)
    best=np.unravel_index(np.argmax(logL),logL.shape)
    return dict(n=len(D['w']),jit=fr['jit'],a1sini_mas=a1s,msini_MJ=msini,chi_none=chi_none,dchi2_best=chi_none+2*mx,
                m16=q(0.16),m50=q(0.5),m84=q(0.84),m95=q(0.95),m99=q(0.997),
                p_abscosi_gt_0p5=float(pc[np.abs(cosis)>0.5].sum()),best_cosi=float(cosis[best[2]]),best_inc=float(np.degrees(np.arccos(cosis[best[2]]))),
                post_cosi=pc.tolist(),cosi=cosis.tolist())
