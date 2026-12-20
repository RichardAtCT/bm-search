# Pre-registration: audit of the hot-Jupiter "3x acceleration excess" (Skydex hunt hot-jupiter-outer-giant-companions)

Status: FROZEN 2026-12-20 10:36 UTC (Richard approved "Freeze as drafted"). Written before any host-versus-field comparison was computed.
Freezing needs Richard's approval; after the freeze every change goes in `CHANGELOG.md` with its reason.

## What is being audited

Skydex entry `gaia-dr4-hot-jupiter-outer-giant-companions` (@SinatrasC, 2026-12-17) claims a 3.00x excess of Gaia DR4
`nss_acceleration_astro` solutions among 726 hot-Jupiter (HJ) hosts over 486 small-planet (SP) hosts matched 1:1 in
(G, log d, BP-RP) (30 vs 10, p = 9e-4), and 10 "brand-new" outer-companion accelerators plus a "Silver" orbit (TOI-3693).

## What was already seen before this document (exploratory, disclosed)

1. The entry's own `summary.json` reports HJ hosts versus 5:1 matched field stars: acceleration 27/513 vs 227/2,565
   (0.60x, HJ *below* field). Together with 10/486 for SP hosts this suggests the "excess" is an SP-host deficit.
   This hypothesis was formed from their numbers, not from ours.
2. Our replication of their 1:1 matching (scripts/04_replicate.py, 20 random matchings) gives a median of 26 vs 5
   accelerations in 522 pairs. The matched SP hosts are 55% Kepler, at median |ecliptic latitude| 62 deg vs 36 deg and
   52 vs 36 Gaia visibility periods: they sit on different parts of the sky with different Gaia scanning.
3. NEA `gaia_dr4_id` is missing for 600 planets; filling it with the DR3 id raises NSS accelerations among all hosts
   from 92 to 240. Missing NEA DR4 ids are concentrated on accelerating stars (whose gaia_source parallax DR4 nulls).
   Every sample below uses the DR3 id where the DR4 id is missing (`scripts/ids.py`).

No host-versus-field rate, no epoch fit of any host and no field-star NSS flag had been computed when this was written.

## Samples (frozen with this document)

- Source: NASA Exoplanet Archive `pscomppars`, queried 2026-12-20 (cache `raw/tap/nea_pscomppars.*`); DR4 source id from
  `gaia_dr4_id`, else `gaia_dr3_id`; DR4 `gaia_source` row required.
- HJ host: any planet with P <= 10 d and either 0.25 <= M <= 13 M_Jup (not an upper limit) or no mass and R >= 0.70 R_Jup;
  hosts with a P <= 10 d planet above 13 M_Jup or with only an upper limit >= 0.25 M_Jup are excluded (the entry's purge).
- SP host: transiting system whose every planet has R < 4 R_Earth and (M < 0.1 M_Jup or no mass).
- Counts at freeze: 690 HJ, 2,392 SP.

## Test A: each class against field stars on the same patch of sky (primary)

- Field pool per host: DR4 `gaia_source` stars within 2.0 deg, |dG| < 0.4, |d(BP-RP)| < 0.1, not an NEA host, with
  parallax within +-20% of the host's. Parallax for hosts and field stars alike = gaia_source.parallax, or where DR4
  nulls it the parallax of the star's NSS solution (acceleration, orbit, resolved pair, multiple), so the pool is not
  biased against accelerating stars. Hosts with no parallax from either source use 1000/NEA sy_dist.
- Controls: the 5 pool stars with the lowest `random_index` (fewer if the pool is smaller; hosts with 0 dropped and counted).
- Flags: `acc` = row in `gaiadr4.nss_acceleration_astro` (main); also `orb` (two_body_orbit or multiple_orbits main),
  `res` (nss_resolved_pair), `any` (any of these).
- Statistic: O/E, where O = number of hosts in a class with the flag and E = sum over hosts of the fraction of that host's
  controls with the flag. p-value: one-sided, from the Poisson-binomial distribution of E's per-host probabilities
  (10^5 simulations). 95% interval for O/E: 2,000 bootstrap resamples of hosts with their controls.
- Decision rule for the `acc` flag (primary):
  - "SP deficit" if O/E(SP) < 1 with p < 0.01 and the 95% interval of O/E(HJ) contains 1.
  - "HJ excess" if O/E(HJ) > 1 with p < 0.01 and the 95% interval of O/E(SP) contains 1.
  - Both, neither, or mixed results are reported as such.
  `orb`, `res` and `any` are reported with the same statistics as secondary results.

## Test B: same survey, same confirmation route (secondary, descriptive)

Using the Test A controls, O/E for `acc` and `any` in: TESS-discovered HJ, TESS-discovered SP, Kepler+K2 HJ, Kepler+K2 SP,
ground-survey HJ (WASP/HAT/KELT/Qatar/XO/TrES/NGTS/MASCARA), SP hosts with a measured mass (pl_bmassprov = Mass) and SP
hosts with radius only (validated). Seven subsets: we expect ~0.35 of them to show p < 0.05 by chance; no threshold claim.

## Test C: one uniform statistic from our own epoch-astrometry fit (secondary)

- Subset: HJ and SP hosts with G <= 13 and d <= 400 pc, each with its first control (lowest random_index) from Test A.
- Data: DataLink EPOCH_ASTROMETRY (DATAMODEL_GAIA, DR4); `src/epochfit.py` processing unchanged from the frozen
  known-host blind search (AF CCDs used_by_agis_al, 4-sigma CCD clip, weighted-median per transit, ML jitter).
- Statistic: dlnL = lnL(9-parameter jerk model) - lnL(5-parameter single star).
- Threshold: the 99th percentile of dlnL over all controls in this subset. Report the fraction of hosts and of controls above
  it per class, with Fisher exact p (one-sided in each direction), and the same with the 95th percentile.
  This test does not depend on ESA's NSS acceptance cuts, which change with magnitude and number of visibility periods.

## Test D: the entry's 10 "Gold" accelerators and Silver TOI-3693 (descriptive)

For each: (1) our dlnL (7p and 9p vs 5p) and the sign of the acceleration in the first and second halves of the data;
(2) DR4 sources within 5 arcsec and WDS entries within 10 arcsec; (3) the host's discovery paper and later papers
on imaging and RV trends, Dai, Wang & Li 2026 (arXiv:2612.10883), Espinoza-Retamal et al. 2026 (arXiv:2612.06423),
the CORALIE 2026 sample (arXiv:2610.25152), and Gaia DR4 `gaia_exoplanet_candidates`; (4) whether the acceleration
allows a stellar companion (M_min(r) above 80 M_Jup at separations that DR4 would not resolve, per
Gaia DR4 resolution theta_50 = 0.184" + (dm/6.35)^3.27, arXiv:2612.17811). Labels: "known", "consistent with stellar",
"planetary or brown dwarf possible", "not reproduced". No new-companion claim is made from acceleration alone.

## Reporting

All of Tests A-D are reported whatever they show, with the controls next to every rate. Unlisted signals are leads, not
discoveries. Nothing is posted to Skydex, and no comment is made on others' entries, without Richard's approval.
