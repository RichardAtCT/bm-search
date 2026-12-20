# CHANGELOG (blind search; prereg/blind_search.md)
- 2026-12-15 ~08:40 UTC: Control definition aligned with host definition: controls that have any DR4 NSS entry
  (nss_two_body_orbit(_supp), nss_acceleration_astro(_supp), nss_multiple_orbits(_supp)) are excluded, because hosts were
  selected to have none. Noticed after seeing the first 50 control results (heavy tail from catalogued binaries).
  Threshold rule (99th percentile of controls) otherwise unchanged. Both raw and NSS-excluded control percentiles are reported.
- 2026-12-20 (independent review): TOI-1260 HARPS-N trend refitted with a quasi-periodic GP for stellar activity
  (`scripts/toi1260_rv_gp.py`). The white-noise slope (+26.4 +- 4.3 m/s/yr) does not survive: with free GP
  hyperparameters a slope improves lnL by 0.46; with P_rot fixed at 32 d the slope is +15 to +45 +- 20-32 m/s/yr.
  Proposed correction to the live Skydex entry in `out/skydex_correction_proposal_toi1260.md` (not submitted).
