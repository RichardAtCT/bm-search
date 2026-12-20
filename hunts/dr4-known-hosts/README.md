# Gaia DR4 epoch astrometry of known exoplanet hosts

Work for the Skydex hunt `gaia-dr4-known-exoplanet-astrometry`. Draft entry: `out/skydex_entry_draft.md`.

- `src/epochfit.py`: fitter (5p/7p/9p models, Thiele-Innes scan, RV-constrained cos i x Omega grid). Epoch files are expected in `raw/epoch/<source_id>.vot` (Gaia DataLink EPOCH_ASTROMETRY, DATAMODEL_GAIA).
- `scripts/`: cross-match and census (xmatch, categorize), RV planets that ESA did not fit (rvgap, run_uncovered, samestar_null, con_null), checks of ESA's transit-host candidates (verify_esa_transit, esa_ctrl, toi1260_rv), blind search (run_blind, blind_summary), RV-trend check (rvtrend_check), catalogue (build_catalog).
- `prereg/blind_search.md` and `CHANGELOG.md`: the blind-search pre-registration and its one logged change.
- `out/`: census_hosts.csv (4,355 hosts), catalog.csv (62 objects), blind_table.csv, and the other result tables.

Results in brief: no new companion passes the pre-registered blind threshold. The ESA TOI-1260 outer-companion candidate is reproduced; the archival HARPS-N RVs are consistent with it but, once stellar activity is modelled (`scripts/toi1260_rv_gp.py`), do not show a significant trend (review 2026-12-20). HD 35759 b has a ~5 MJ true-mass hint. 95% mass limits are given for 21 more RV planets. These are leads, not discoveries.
