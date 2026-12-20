"""Test D (2): DR4 sources within 5" and WDS entries within 10" of the entry's 10 Gold accelerators and TOI-3693."""
import pandas as pd, numpy as np, os
from q import q, GAIA
a = pd.read_csv('/tmp/skydex/findings/code/gaia-dr4-hot-jupiter-outer-giant-companions/vetted_hj_accelerators.csv', dtype={'dr4_source_id': str})
o = pd.read_csv('/tmp/skydex/findings/code/gaia-dr4-hot-jupiter-outer-giant-companions/vetted_hj_orbits.csv', dtype={'dr4_source_id': str})
g = pd.concat([a[a.category=='NEW_GOLD'], o[o.hostname=='TOI-3693']])[['hostname','dr4_source_id','ra_deg','dec_deg']]
h = pd.read_parquet('../work/hosts.parquet'); h['sid'] = h.sid.astype(str)
g = g.merge(h[['sid','ra','dec','phot_g_mean_mag','parallax','ruwe','ipd_frac_multi_peak','astrometric_params','acc_type','acc_sig','orb_type','res_type']], left_on='dr4_source_id', right_on='sid', how='left')
rows = []
for r in g.itertuples():
    nb = q(f'nb5_{r.dr4_source_id}', GAIA, f"SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, pmra, pmdec, DISTANCE(POINT(ra,dec),POINT({r.ra},{r.dec}))*3600 AS sep FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({r.ra},{r.dec},{5/3600}))")
    nb = nb[nb.source_id.astype(str) != r.dr4_source_id]
    rows.append(dict(hostname=r.hostname, n_nb5=len(nb), nb=';'.join(f'{s:.2f}"/dG={m - r.phot_g_mean_mag:.1f}/plx={p:.2f}' for s, m, p in zip(nb.sep, nb.phot_g_mean_mag, nb.parallax))))
nbt = pd.DataFrame(rows)
from astroquery.vizier import Vizier
V = Vizier(vizier_server='vizier.cfa.harvard.edu', columns=['WDS', 'Disc', 'Comp', 'sep1', 'sep2', 'mag1', 'mag2', 'Obs1', 'Obs2'], row_limit=50)
import astropy.units as u
from astropy.coordinates import SkyCoord
w = []
for r in g.itertuples():
    try:
        t = V.query_region(SkyCoord(r.ra, r.dec, unit='deg'), radius=10*u.arcsec, catalog='B/wds/wds')
        w.append('; '.join(f"{x['Disc']} {x['Comp']} sep {x['sep2']} m {x['mag1']}/{x['mag2']}" for x in t[0]) if len(t) else '')
    except Exception as e: w.append('ERR ' + str(e)[:60])
g['wds10'] = w
out = g.merge(nbt, on='hostname')
out.to_csv('../out/gold_neighbours.csv', index=False)
print(out[['hostname','phot_g_mean_mag','parallax','ruwe','ipd_frac_multi_peak','acc_type','acc_sig','n_nb5','nb','wds10']].to_string())
