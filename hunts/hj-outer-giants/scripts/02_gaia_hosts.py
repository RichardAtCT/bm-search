"""DR4 gaia_source + NSS-table membership for every NEA host with a DR4 id (chunked IN lists, cached)."""
import pandas as pd, numpy as np
from q import q, GAIA
nea = pd.read_parquet('../raw/tap/nea_pscomppars.parquet')
from ids import host_ids
ids = sorted(set(host_ids(nea).sid.astype(str)))  # strings: float parsing loses precision
print(len(ids), 'unique DR4 ids')
GS = 'source_id,ra,dec,l,b,ecl_lat,phot_g_mean_mag,bp_rp,parallax,parallax_error,distance_gspphot,ruwe,astrometric_params,ipd_frac_multi_peak,ipd_gof_harmonic_amplitude,visibility_periods_used,astrometric_matched_transits,astrometric_n_good_obs_al,astrometric_excess_noise,blended,unreliable_astrometry,radial_velocity,radial_velocity_error,rv_nb_transits,rv_renormalised_gof,random_index'
TABS = {'acc':'nss_acceleration_astro','acc_s':'nss_acceleration_astro_supp','orb':'nss_two_body_orbit','orb_s':'nss_two_body_orbit_supp',
        'res':'nss_resolved_pair','res_s':'nss_resolved_pair_supp','mult':'nss_multiple_orbits','mult_s':'nss_multiple_orbits_supp'}
out = []
for i in range(0, len(ids), 400):
    ch = ','.join(ids[i:i+400])
    out.append(q(f'gs_hosts_{i//400:02d}', GAIA, f'SELECT {GS} FROM gaiadr4.gaia_source WHERE source_id IN ({ch})'))
gs = pd.concat(out); gs['source_id'] = gs.source_id.astype('int64')
for k, t in TABS.items():
    sel = 'source_id, solution_type, significance' if k.startswith('acc') else 'source_id, solution_type'
    if k.startswith('res'): sel = 'source_id, solution_type'
    parts = []
    for i in range(0, len(ids), 400):
        ch = ','.join(ids[i:i+400])
        parts.append(q(f'{k}_hosts_{i//400:02d}', GAIA, f'SELECT {sel} FROM gaiadr4.{t} WHERE source_id IN ({ch})'))
    d = pd.concat(parts); d['source_id'] = d.source_id.astype('int64')
    print(k, len(d))
    d = d.drop_duplicates('source_id').rename(columns={'solution_type': f'{k}_type'} | ({'significance': f'{k}_sig'} if 'significance' in d else {}))
    gs = gs.merge(d, on='source_id', how='left')
gs.to_parquet('../work/hosts_gaia.parquet', index=False)
print(len(gs), gs.parallax.isna().sum(), 'null parallax')
print(gs[gs.acc_type.notna()].parallax.isna().mean(), 'frac null plx among acc')
