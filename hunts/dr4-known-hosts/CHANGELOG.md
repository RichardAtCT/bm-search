# CHANGELOG (blind search; prereg/blind_search.md)
- 2026-12-15 ~08:40 UTC: Control definition aligned with host definition: controls that have any DR4 NSS entry
  (nss_two_body_orbit(_supp), nss_acceleration_astro(_supp), nss_multiple_orbits(_supp)) are excluded, because hosts were
  selected to have none. Noticed after seeing the first 50 control results (heavy tail from catalogued binaries).
  Threshold rule (99th percentile of controls) otherwise unchanged. Both raw and NSS-excluded control percentiles are reported.
