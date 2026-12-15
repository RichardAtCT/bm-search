import sys,os,json; sys.path.insert(0,'src')
import epochfit as ef, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
r=pd.read_csv('work/rv_uncovered.csv',dtype={'sid4':'int64'})
allp=pd.read_csv('work/planets.csv',dtype={'sid4':'Int64'})
gs=pd.read_csv('raw/dr4/gaia_source.csv').set_index('source_id')
rows=[]
for _,p in r.iterrows():
    sid=int(p.sid4); fn=f'raw/epoch/{sid}.vot'
    if not os.path.exists(fn): print('missing',p.pl_name); continue
    if not (p.pl_rvamp>0) or not (p.pl_orbper>0): print('noK',p.pl_name); continue
    D=ef.load(sid)
    e=p.pl_orbeccen if p.pl_orbeccen==p.pl_orbeccen else 0.0
    om=p.pl_orblper if p.pl_orblper==p.pl_orblper else 90.0
    oth=allp[(allp.sid4==sid)&(allp.pl_name!=p.pl_name)&(allp.pl_orbper>20)]
    others=[(o.pl_orbper,(o.pl_orbeccen if o.pl_orbeccen==o.pl_orbeccen else 0.0),(o.pl_orbtper if o.pl_orbtper==o.pl_orbtper else D['jd'].min())) for _,o in oth.iterrows()]
    out={}
    for mode in ['tp','free']:
        if mode=='tp' and not (p.pl_orbtper==p.pl_orbtper): continue
        c=ef.constrained_rv(D,p.pl_orbper,e,p.pl_rvamp,om,gs.parallax[sid],p.st_mass,tp=(p.pl_orbtper if mode=='tp' else None),others=others)
        out[mode]=c
    c=out.get('tp',out['free']); cf=out['free']
    rows.append(dict(planet=p.pl_name,sid=sid,P=p.pl_orbper,K=p.pl_rvamp,e=e,msini_nea=p.msini,prov=p.pl_bmassprov,G=gs.phot_g_mean_mag[sid],plx=gs.parallax[sid],ruwe=gs.ruwe[sid],
        a1sini_mas=c['a1sini_mas'],n=c['n'],jit=c['jit'],mode='tp' if 'tp' in out else 'free',msini=c['msini_MJ'],m16=c['m16'],m50=c['m50'],m84=c['m84'],m95=c['m95'],m99=c['m99'],dchi2=c['dchi2_best'],best_inc=c['best_inc'],
        free_m50=cf['m50'],free_m95=cf['m95'],free_dchi2=cf['dchi2_best']))
    print(rows[-1]['planet'],round(c['msini_MJ'],2),round(c['m50'],2),round(c['m95'],2),round(c['dchi2_best'],1),flush=True)
pd.DataFrame(rows).to_csv('work/uncovered_constrained.csv',index=False)
