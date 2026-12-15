"""Does the Gaia DR4 epoch astrometry of a host predict a published RV trend?
Grid over (P, e, tp) with linear Thiele-Innes terms; posterior weights exp(-chi2/2) (flat in log P, e, phase);
for each grid point draw TI from its covariance, convert to Campbell, predict d(RV)/dt at the RV epoch
(dark companion, a1 = a0/plx). Node ambiguity -> report |slope|.
usage: python3 rvtrend_check.py SID JD_RV_MID PLX_MAS [obs_slope_m_s_yr obs_err]"""
import sys; sys.path.insert(0,'../src')
import numpy as np, epochfit as ef
sid=int(sys.argv[1]); jd0=float(sys.argv[2]); plx=float(sys.argv[3])
obs=float(sys.argv[4]) if len(sys.argv)>4 else None; obse=float(sys.argv[5]) if len(sys.argv)>5 else None
D=ef.load(sid); D=ef.clip_transits(D)[0]
M0=ef.base(D,0); f0=ef.jitter_fit(M0,D['w'],D['sig']); jit=f0['jit']
v=D['sig']**2+jit**2; _,_,c0,_=ef.wls(M0,D['w'],v)
rng=np.random.default_rng(7); AU=1.495978707e11
Ps=np.exp(np.linspace(np.log(100),np.log(5000),70)); es=[0,0.2,0.4,0.6,0.8]; nph=24
rows=[]
for P in Ps:
  for e in es:
    for k in range(nph):
      tp=2457936.875+P*k/nph
      M=np.column_stack([M0,ef.orbit_cols(D,P,e,tp)])
      x,_,c1,cov=ef.wls(M,D['w'],v)
      rows.append((P,e,tp,c1,x[-4:],cov[-4:,-4:]))
chi=np.array([r[3] for r in rows]); wt=np.exp(-(chi-chi.min())/2); wt/=wt.sum()
print('dchi2 best vs single star %.1f, jitter %.3f mas, n=%d'%(c0-chi.min(),jit,len(D['w'])))
ib=np.argmax(wt); print('best P %.0f e %.1f'%(rows[ib][0],rows[ib][1]))
def rv(t,P,e,tp,om,K):
    Mn=2*np.pi*(t-tp)/P; E=Mn.copy()
    for _ in range(50): E-=(E-e*np.sin(E)-Mn)/(1-e*np.cos(E))
    nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2))
    return K*(np.cos(nu+om)+e*np.cos(om))
idx=rng.choice(len(rows),4000,p=wt); sl=[];Ps_=[];a0s=[]
for i in idx:
    P,e,tp,_,x,C=rows[i]
    A,B,F,G=rng.multivariate_normal(x,C)
    a0,om,Om,inc=ef.ti_to_campbell(A,B,F,G)
    K=2*np.pi*(a0/plx)*AU*np.sin(np.radians(inc))/(P*86400*np.sqrt(1-e*e))
    s=(rv(jd0+5,P,e,tp,np.radians(om),K)-rv(jd0-5,P,e,tp,np.radians(om),K))/10*365.25
    sl.append(abs(s)); Ps_.append(P); a0s.append(a0)
sl=np.array(sl)
print('posterior P 16/50/84: %.0f %.0f %.0f'%tuple(np.percentile(Ps_,[16,50,84])))
print('posterior a0 mas 16/50/84: %.3f %.3f %.3f'%tuple(np.percentile(a0s,[16,50,84])))
print('predicted |dRV/dt| m/s/yr 5/16/50/84/95: '+' '.join('%.0f'%q for q in np.percentile(sl,[5,16,50,84,95])))
if obs is not None:
    print('observed %.0f +- %.0f ; P(|pred| >= observed-2sigma) = %.2f ; P(|pred| within 2 sigma) = %.2f'%(obs,obse,np.mean(sl>=obs-2*obse),np.mean(abs(sl-obs)<2*obse)))
