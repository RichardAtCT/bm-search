"""Host classes following the census entry's stated definitions, plus our additions (survey, method)."""
import pandas as pd, numpy as np
nea = pd.read_parquet('../raw/tap/nea_pscomppars.parquet')
gs = pd.read_parquet('../work/hosts_gaia.parquet')
from ids import host_ids
nea = host_ids(nea)
mj, rj, re_ = nea.pl_bmassj, nea.pl_radj, nea.pl_rade
lim = nea.pl_bmassjlim.fillna(0) != 0
is_hj = (nea.pl_orbper <= 10) & (((mj >= 0.25) & (mj <= 13) & ~lim) | (mj.isna() & (rj >= 0.70)))
is_contam = (nea.pl_orbper <= 10) & ((mj > 13) | (lim & (mj >= 0.25)))
is_small = (re_ < 4) & ((mj.isna()) | (mj < 0.1))
g = nea.groupby('sid')
h = pd.DataFrame({'hostname': g.hostname.first(), 'n_pl': g.size(), 'hj': g.apply(lambda d: is_hj[d.index].any()),
    'contam': g.apply(lambda d: is_contam[d.index].any()), 'all_small': g.apply(lambda d: is_small[d.index].all()),
    'any_giant_any_P': g.apply(lambda d: ((d.pl_bmassj >= 0.3) | (d.pl_radj >= 0.7)).any()),
    'sy_dist': g.sy_dist.first(), 'sy_snum': g.sy_snum.first(), 'st_teff': g.st_teff.first(), 'st_mass': g.st_mass.first(), 'st_met': g.st_met.first(),
    'tran': g.tran_flag.max(), 'rv': g.rv_flag.max(),
    'disc_fac': g.apply(lambda d: d.sort_values('disc_year').disc_facility.iloc[0]),
    'disc_meth': g.apply(lambda d: d.sort_values('disc_year').discoverymethod.iloc[0]),
    'hj_mass_known': g.apply(lambda d: (is_hj[d.index] & d.pl_bmassj.notna() & (d.pl_bmassprov.astype(str)!='')).any()),
    'pl_bmassprov': g.pl_bmassprov.first()}).reset_index()
h = h.merge(gs, left_on='sid', right_on='source_id', how='inner')
def survey(f):
    f = str(f)
    for k, v in [('Kepler','Kepler'),('K2','K2'),('Transiting Exoplanet Survey','TESS'),('TESS','TESS'),('WASP','WASP'),('HATNet','HAT'),('HATSouth','HAT'),('KELT','KELT'),('Qatar','Qatar'),('XO','XO'),('TrES','TrES'),('CoRoT','CoRoT'),('Next-Generation','NGTS'),('MASCARA','MASCARA')]:
        if k in f: return v
    return 'other'
h['survey'] = h.disc_fac.map(survey)
h['cls'] = np.where(h.hj & ~h.contam, 'HJ', np.where(h.all_small & (h.tran == 1), 'SP', 'other'))
nss = ['acc_type','acc_s_type','orb_type','orb_s_type','res_type','mult_type','mult_s_type']
h['f_acc'] = h.acc_type.notna(); h['f_orb'] = h.orb_type.notna() | h.mult_type.notna(); h['f_res'] = h.res_type.notna()
h['f_any'] = h[['acc_type','orb_type','res_type','mult_type']].notna().any(axis=1)
h['f_acc_any'] = h.acc_type.notna() | h.acc_s_type.notna()
h.to_parquet('../work/hosts.parquet', index=False)
print(h.cls.value_counts())
for c in ['HJ','SP']:
    d = h[h.cls==c]; print(c, len(d), 'acc %.2f%% orb %.2f%% res %.2f%% any %.2f%%' % tuple(100*d[k].mean() for k in ['f_acc','f_orb','f_res','f_any']))
    print(d.survey.value_counts().head(8).to_dict())
