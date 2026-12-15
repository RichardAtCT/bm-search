# Pre-registration: blind search for unseen companions of known exoplanet hosts in Gaia DR4 epoch astrometry
Written 2026-12-15 ~07:30 UTC, before any blind-search fit was run on hosts or controls.

Sample (hosts): NASA Exoplanet Archive pscomppars hosts (queried 2026-12-15) with a Gaia DR4 id, DR4 G < 13, DR4 parallax > 5 mas,
NOT in ESA's known-system tables (gaiadr4.rv_constrained_single_systems, rv_constrained_multiple_systems,
rv_combined_orbital_solutions) and with NO entry in nss_two_body_orbit(_supp), nss_acceleration_astro(_supp), nss_multiple_orbits(_supp). N = 823.

Controls: one random Gaia DR4 star per host, not a known host, |dG| < 0.25 mag, parallax within +-30 %, drawn by random_index.
Identical processing.

Processing: AF CCDs with used_by_agis_al, 4-sigma CCD clip, weighted-median per transit, 5-sigma transit clip on single-star residuals.
Models: 5-parameter (S), acceleration (7p), jerk (9p), and Keplerian (Thiele-Innes linear scan; P 30-4000 d, e in {0,0.4,0.7}, 8 phases).
Each with maximum-likelihood jitter. Statistic: dlnL = lnL(model) - lnL(S).

Detection threshold: the 99th percentile of the control-star distribution of max(dlnL_orbit - 2*4, dlnL_jerk - 2*2) (i.e. per-model AIC-like penalty),
so that the expected false-alarm rate is 1 % (~8 false alarms in 823). Any host above threshold is a lead, then checked
(a) both fields-of-view separately, (b) early/late halves, (c) companion mass from a0 with DR4 parallax and NEA stellar mass, (d) literature.
Known planets that predict the signal are not "hidden" companions.
Nothing about these thresholds will be changed after looking at host results; any change is logged in CHANGELOG with the reason.
