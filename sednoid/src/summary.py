"""Per-field summary: area, depth, fake-recovery completeness vs magnitude."""
import sys, glob, json, os
import numpy as np, pandas as pd
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
field = sys.argv[1]; od = f'{ROOT}/out/{field}'
S = [dict(json.load(open(f)), key=os.path.basename(f)[:-11]) for f in glob.glob(f'{od}/*_stats.json')]
S = pd.DataFrame(S)
F = pd.concat([pd.read_csv(f) for f in glob.glob(f'{od}/*_fakes.csv')])
F = F[F.rec >= 0]
ccd_deg2 = 2046*4094*(0.263/3600)**2
S['night'] = S.key.str.split('_c').str[0]
area = S.groupby('night').apply(lambda g: len(g)*ccd_deg2*(1 - g.static_frac.mean() - g.hot_frac.mean())).to_dict()
bins = np.arange(22.5, 27.0, 0.5)
F['bin'] = pd.cut(F.mag, bins)
comp = F.groupby('bin', observed=True).rec.agg(['mean', 'size'])
# 50% completeness magnitude by interpolation
c = comp['mean'].values; mids = bins[:-1] + 0.25
m50 = np.interp(0.5, c[::-1], mids[::-1]) if (c < 0.5).any() else np.nan
out = dict(field=field, ccd_nights=len(S), nights=S.night.nunique(), area_deg2_per_night={k: round(v, 2) for k, v in area.items()},
           median_stack_depth_5sig=round(S.limS.median(), 2), median_single_depth=round(S.lim1.median(), 2), m50_fakes=round(float(m50), 2),
           median_fwhm_as=round(S.fwhm_as.median(), 2), median_span_hr=round(S.span_hr.median(), 2), median_nexp=int(S.n.median()))
print(json.dumps(out, indent=1)); print(comp.round(2).to_string())
json.dump(out, open(f'{od}/summary.json', 'w'), indent=1); comp.to_csv(f'{od}/completeness.csv')
