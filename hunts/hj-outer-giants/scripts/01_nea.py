from q import q, NEA
cols = 'pl_name,hostname,gaia_dr4_id,gaia_dr3_id,tic_id,ra,dec,sy_dist,sy_gaiamag,sy_snum,sy_pnum,pl_orbper,pl_bmassj,pl_bmassjlim,pl_bmassprov,pl_radj,pl_rade,pl_orbeccen,discoverymethod,disc_facility,disc_year,st_teff,st_mass,st_met,st_age,tran_flag,rv_flag'
df = q('nea_pscomppars', NEA, f'select {cols} from pscomppars')
print(len(df)); print(df.discoverymethod.value_counts().head()); print(df.gaia_dr4_id.notna().mean())
