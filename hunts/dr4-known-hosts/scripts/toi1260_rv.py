import numpy as np, re
rows=[l for l in open('lit/2104.05653/all_rv.tex') if re.match(r'^\s*\d{4}\.\d+',l)]
d=np.array([[float(x) for x in r.split('&')[:3]] for r in rows]); t=d[:,0]+2457000; rv=d[:,1]; e_rv=d[:,2]
print('RV span days',t.max()-t.min(), 'n',len(t), 'dates',t.min(),t.max())
# data fit: offset + slope + quad + sinusoids for b (3.127 d) and c (7.493 d) (circular)
def design(t,quad=True):
    tt=(t-t.mean())/365.25
    cols=[np.ones_like(t),tt]+([tt**2] if quad else [])
    for P in (3.127,7.493,16.61):
        cols+= [np.sin(2*np.pi*t/P),np.cos(2*np.pi*t/P)]
    return np.column_stack(cols)
for quad in (False,True):
    M=design(t,quad); W=1/e_rv**2
    A=M.T@(M*W[:,None]); x=np.linalg.solve(A,M.T@(rv*W)); C=np.linalg.inv(A); r=rv-M@x
    jit=np.sqrt(max(np.var(r)-np.mean(e_rv**2),0))
    W=1/(e_rv**2+jit**2); A=M.T@(M*W[:,None]); x=np.linalg.solve(A,M.T@(rv*W)); C=np.linalg.inv(A)
    print('quad' if quad else 'lin','slope m/s/yr %.1f +- %.1f'%(x[1],np.sqrt(C[1,1])), ('curv m/s/yr2 %.1f +- %.1f'%(2*x[2],2*np.sqrt(C[2,2])) if quad else ''),'jit',round(jit,2))
# Gaia orbit prediction (MC over DR4 Orbital solution errors)
rng=np.random.default_rng(3); N=20000
P=rng.normal(1595.1,195.0,N); e=np.clip(rng.normal(0.569,0.171,N),0,0.95); a0=rng.normal(0.1303,0.0140,N)
tp=2457936.875+rng.normal(-77.4,55.7,N); om=np.radians(rng.normal(201.75,18.0,N)); inc=np.radians(rng.normal(88.12,4.0,N)); plx=13.572
a1=a0/plx*1.495978707e11  # m
K=2*np.pi*a1*np.sin(inc)/(P*86400*np.sqrt(1-e*e))
def rvmodel(tt,k):
    M=2*np.pi*(tt-tp[k])/P[k]; E=M.copy()
    for _ in range(60): E-=(E-e[k]*np.sin(E)-M)/(1-e[k]*np.cos(E))
    nu=2*np.arctan2(np.sqrt(1+e[k])*np.sin(E/2),np.sqrt(1-e[k])*np.cos(E/2))
    return K[k]*(np.cos(nu+om[k])+e[k]*np.cos(om[k]))
tgrid=np.linspace(t.min(),t.max(),50); tt=(tgrid-t.mean())/365.25
sl=[];cu=[]
for k in range(3000):
    for sgn in (1,-1):
        y=sgn*rvmodel(tgrid,k); c=np.polyfit(tt,y,2); sl.append(c[1]); cu.append(2*c[0])
sl=np.abs(np.array(sl)); cu=np.array(cu)
print('Gaia-predicted K median %.0f m/s (16-84 %.0f-%.0f)'%(np.median(K),*np.percentile(K,[16,84])))
print('predicted |slope| over RV window m/s/yr: median %.0f, 5%% %.0f, 95%% %.0f'%(np.median(sl),np.percentile(sl,5),np.percentile(sl,95)))
print('fraction of orbit draws with |slope|<3x data error:', np.mean(sl<3*15))
