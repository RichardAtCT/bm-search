---
id: gaia-dr4-known-planet-hosts-census
name: TOI-1260
batch_count: 62
hunt: gaia-dr4-known-exoplanet-astrometry
short_description: 'Gaia DR4 epoch astrometry of 4,355 known planet hosts: census, mass limits and a blind companion search'
claim: 'Census and independent re-analysis of Gaia DR4 epoch astrometry for 4,355 NASA Exoplanet Archive hosts: archival HARPS-N RVs of TOI-1260 show a +26 to +36 m/s/yr trend matching the ESA candidate outer companion (predicted |slope| ~32 m/s/yr); RV-constrained fits give a ~5 MJ true-mass hint for HD 35759 b and 95% upper limits for 21 more RV planets that ESA did not fit; a pre-registered blind search of 823 un-catalogued hosts finds no new companion (2 hosts pass, both explained).'
claim_type: confirmation
status: candidate
kind: exoplanet-host-astrometric-census
moving: false
discoverer: Richard Atkinson (@RichardAtCT)
discovered_date: '2026-12-15'
viewer: data-plot
images:
  cutout: null
  cutout_label: null
  fov_arcsec: 60
  survey: ps1
  blink_surveys:
  - ps1
  - dss2
  scale_label: null
  figure: null
  figure_caption: null
coords:
  ra_deg: 157.1438304
  dec_deg: 65.8541531
  epoch_mjd: 57936.375
identifiers:
- TOI-1260
- Gaia DR4 1053809778428567680
- Gaia-ASOI-00114
- HD 35759 (Gaia DR4 287622247440034688)
summary_rows:
- label: hosts checked
  value: 4,355 NEA hosts with a Gaia DR4 id
  dim: 454 already fitted by ESA; 96 NSS orbit; 59 acceleration
- label: lead
  value: TOI-1260 outer companion (ESA candidate)
  dim: P 1585 d · a0 0.134 mas · i 89° · ~3 MJ
- label: RV test
  value: HARPS-N trend +26 ± 4 m/s/yr
  dim: +36 ± 4 after activity decorrelation; orbit predicts |slope| 32 (5–147)
- label: new true-mass hint
  value: HD 35759 b ≈ 5.4 MJ
  dim: '16–84%: 4.0–8.1 MJ (m sin i 3.8); 0/25 controls reach it'
- label: blind search
  value: 0 new companions in 823 hosts
  dim: pre-registered 1% threshold from 587 matched controls
- label: sanity check
  value: perspective acceleration recovered
  dim: Kapteyn 1.100 vs 1.100, Teegarden 0.186 vs 0.185 mas/yr²
viewer_data:
  export_pill: TOI-1260 · HARPS-N residual RVs vs Gaia DR4 orbit prediction
  plot:
    mode: timeseries
    x_label: BJD − 2459000 (d)
    y_label: HARPS-N RV after removing planets b, c, d (m/s)
    legend_pos: top-left
    series:
    - label: HARPS-N residual RVs (Georgieva+2021)
      color: '#1d4ed8'
      style: points
      points:
      - - -137.37
        - -9.42
        - 1.72
      - - -137.33
        - -11.22
        - 1.34
      - - -136.33
        - -9.13
        - 1.24
      - - -136.22
        - -8.49
        - 1.18
      - - -135.35
        - -4.63
        - 1.49
      - - -135.24
        - -6.55
        - 1.57
      - - -134.37
        - -3.9
        - 1.19
      - - -134.23
        - -5.86
        - 1.43
      - - -130.29
        - 6.7
        - 1.55
      - - -103.43
        - -1.27
        - 1.44
      - - -103.32
        - -1.35
        - 1.39
      - - -101.43
        - -0.37
        - 1.07
      - - -74.36
        - 2.43
        - 1.75
      - - -73.35
        - -0.45
        - 2.12
      - - -70.36
        - -7.39
        - 1.19
      - - -69.58
        - -7.65
        - 2.29
      - - -30.47
        - 0.71
        - 2.61
      - - -28.48
        - -2.92
        - 1.3
      - - 0.41
        - 1.2
        - 1.27
      - - 0.45
        - 3.66
        - 1.49
      - - 1.42
        - 1.61
        - 1.12
      - - 1.46
        - 0.9
        - 0.95
      - - 2.42
        - 0.95
        - 0.91
      - - 2.46
        - 3.36
        - 1.31
      - - 11.41
        - 7.49
        - 2.21
      - - 11.44
        - 3.78
        - 2.84
      - - 12.41
        - 8.62
        - 1.83
      - - 12.45
        - 9.22
        - 1.91
      - - 13.42
        - 1.24
        - 1.73
      - - 13.45
        - 1.35
        - 2.33
      - - 13.48
        - 10.12
        - 3.14
      - - 14.43
        - 10.74
        - 1.85
      - - 14.47
        - 9.3
        - 1.7
    - label: Gaia DR4 orbit prediction (central values; sign and offset set by RVs)
      color: '#dc2626'
      style: line
      points:
      - - -142.37
        - -8.16
      - - -135.63
        - -7.68
      - - -128.88
        - -7.2
      - - -122.14
        - -6.7
      - - -115.4
        - -6.2
      - - -108.65
        - -5.68
      - - -101.91
        - -5.16
      - - -95.17
        - -4.62
      - - -88.43
        - -4.07
      - - -81.68
        - -3.52
      - - -74.94
        - -2.95
      - - -68.2
        - -2.37
      - - -61.45
        - -1.77
      - - -54.71
        - -1.17
      - - -47.97
        - -0.55
      - - -41.22
        - 0.08
      - - -34.48
        - 0.73
      - - -27.74
        - 1.39
      - - -20.99
        - 2.06
      - - -14.25
        - 2.75
      - - -7.51
        - 3.46
      - - -0.76
        - 4.18
      - - 5.98
        - 4.92
      - - 12.72
        - 5.68
      - - 19.47
        - 6.45
    - label: Linear trend fit, +26 m/s/yr
      color: '#6b7280'
      style: dashed
      points:
      - - -142.37
        - -6.45
      - - 19.47
        - 5.16
reproduce:
  command: python3 -I findings/code/gaia-dr4-known-planet-hosts-census/verify.py
  files:
  - path: findings/code/gaia-dr4-known-planet-hosts-census/catalog.csv
    label: All 62 objects reported (three groups), with masses, caps, statistics and notes
  - path: findings/code/gaia-dr4-known-planet-hosts-census/census_hosts.csv
    label: 'Census: DR4 status of all 4,355 NEA hosts'
  - path: findings/code/gaia-dr4-known-planet-hosts-census/toi1260_rv.json
    label: TOI-1260 HARPS-N residual RVs and Gaia-predicted curve
  - path: findings/code/gaia-dr4-known-planet-hosts-census/epochfit.py
    label: Epoch-astrometry fitter (5p/7p/9p, Thiele-Innes scan, RV-constrained grid)
  - path: findings/code/gaia-dr4-known-planet-hosts-census/verify.py
    label: 'Offline check: recomputes TOI-1260 trend and summary counts from the attached files'
  - path: findings/code/gaia-dr4-known-planet-hosts-census/blind_search_prereg.md
    label: Pre-registration and changelog of the blind search
  - path: findings/code/gaia-dr4-known-planet-hosts-census/hd22781_entry_vs_esa_tables.csv
    label: 'Overlap check: the 10 HD 22781-entry planets in ESA rv_constrained tables'
  repo: https://github.com/RichardAtCT/bm-search/tree/claude/project-thread-of5v4n/hunts/dr4-known-hosts
  data_inputs: ESA Gaia DR4 TAP (gaia_source, nss_*, rv_constrained_single_systems, rv_constrained_multiple_systems, rv_combined_orbital_solutions, gaia_exoplanet_candidates) and DataLink EPOCH_ASTROMETRY (DATAMODEL_GAIA); NASA Exoplanet Archive pscomppars (2026-12-15); HARPS-N RVs from Georgieva+2021 arXiv:2104.05653 source.
credit:
  observed_by: ESA Gaia (DR4); HARPS-N (Georgieva et al. 2021); RV and transit discovery teams via NASA Exoplanet Archive
  measured_by: Richard Atkinson (@RichardAtCT), with Claude (Anthropic) as analysis assistant
  found_by: Richard Atkinson (@RichardAtCT)
data:
  survey: Gaia DR4 epoch astrometry + NASA Exoplanet Archive
  release: Gaia DR4 (2026-12); NEA 2026-12-15
  usage_rules: Public ESA Gaia and NASA Exoplanet Archive data; HARPS-N RVs as published
known_check:
  date: '2026-12-15'
  sources:
  - Gaia DR4 nss_two_body_orbit(_supp), nss_acceleration_astro(_supp), nss_multiple_orbits(_supp), nss_masses, gaia_exoplanet_candidates
  - Gaia DR4 rv_constrained_single_systems, rv_constrained_multiple_systems, rv_combined_orbital_solutions
  - ESA Gaia Exoplanet Candidate paper arXiv:2612.15775; DR4 exoplanet pipeline arXiv:2612.02820
  - Dai, Wang & Li 2026 arXiv:2612.10883 (DR4 inner-outer alignment, 3,313 transit hosts)
  - GEODES II arXiv:2612.20585; ExoPlanetLab arXiv:2611.13770
  - Korth+2023 arXiv:2305.15565 (TOI-1130); Mantovan+2026 arXiv:2606.30799 (TOI-1533); Kiefer+2020; Feng+2022
  - Skydex llms.txt and findings/ (hip-99770-gaia-dr4-astrometric-bend, hd-22781-b-and-six-gaia-dr4-true-masses)
  result: TOI-1260 outer companion is an ESA candidate (Gaia-ASOI-00114) and appears in Dai+2026; the RV-trend agreement is not reported there or by ESA, which called the companion possibly spurious because RVs should show a trend. No DR4 inclination or true mass found for HD 35759 b. The TOI-1130 outer companion recovered blind here is already in Dai+2026. All 10 planets of the hd-22781-b-and-six entry are already in ESA rv_constrained tables.
reported_to: not yet
---

## Evidence

- **What this entry is.** A full pass over Gaia DR4 for every NASA Exoplanet Archive host (4,355 with a DR4 id), done in three parts: (A) independent refits of the ESA candidate outer companions of transiting-planet hosts, with an archival radial-velocity (RV) test; (B) RV-constrained fits for RV planets that ESA's own known-system tables leave out; (C) a pre-registered blind search of 823 hosts that have no DR4 non-single-star (NSS) entry. ESA already fitted 454 of the hosts in `rv_constrained_single_systems`, `rv_constrained_multiple_systems` and `rv_combined_orbital_solutions`. Re-reporting those as new would be wrong, so they are excluded from parts B and C.
- **Fitter validation.** The code reproduces ESA's RV-constrained true masses for about 20 of 24 usable benchmark systems (e.g. HD 136118 b 14.5 vs 14.7 MJ, HD 39091 b 11.1 vs 10.6, HD 214823 b 19.4 vs 20.5, HD 70642 b 3.35 vs 3.38). It also matches the DR4 `nss_masses` values for three companions ESA solved blind (TYC 4998-437-1 b 34.4 vs 37.6 MJ, HIP 105707 b 26.4 vs 26.7, HD 178911 B b 8.4 vs 7.9). In the blind search it recovers the perspective acceleration of the three fast-moving nearby hosts to within 5% (Kapteyn's star 1.100 vs expected 1.100 mas/yr², Barnard's star 1.34 vs 1.28, Teegarden's star 0.186 vs 0.185).
- **TOI-1260 (lead).** ESA lists an outer-companion candidate, Gaia-ASOI-00114 (OrbitalAlternative, P = 1585 d, e = 0.56, a0 = 0.130 mas, i = 88°). The ESA exoplanet-candidate paper (arXiv:2612.15775) calls it possibly spurious, because the RVs should then show a trend. An independent refit of the epoch astrometry gives ΔlnL = 65.7 (a0 = 0.134 mas, i = 89.4°, ≈ 3 MJ). The signal appears in both even and odd transits (ΔlnL 37 / 31). Only 2 of 80 field stars without NSS entries reach this value at the same fixed orbit. The 33 published HARPS-N RVs (Georgieva et al. 2021, 2020-01 to 2020-06) were refitted after removing sinusoids for planets b, c and d. They show a linear trend of **+26.4 ± 4.4 m/s/yr**, or **+36.4 ± 4.1 m/s/yr** when the FWHM, BIS and S-index are decorrelated at the same time. A Monte Carlo over the DR4 orbit's errors predicts K = 81 (66–105) m/s and an |RV slope| in that window of 32 m/s/yr median (5–95%: 5–147). The plot shows the residual RVs, a linear fit, and the orbit prediction at central values, with its sign and offset set by the RVs. The RV sign also selects one of the two node solutions that astrometry alone cannot separate.
- **Other ESA transit-host candidates (group A).** Refits reproduce K2-284 (ΔlnL 69.7, 6.6 MJ), TIC 390586021 (54.6, 9.1 MJ), TOI-1533 (127, 9.1 MJ), TOI-756 d (40, 4.6 MJ), TOI-5614 (19, 7.0 MJ) and TOI-5217 (16, 17.6 MJ). TOI-1416's 12.5-day orbit is not recovered (7.7), which agrees with ESA's own "spurious" verdict. For TOI-1533, the predicted RV change over the TRES baseline (58–230 m/s) agrees with the ~200 m/s drift reported by Mantovan et al. 2026.
- **HD 35759 b (group B).** At the RV ephemeris (P = 82.5 d, m sin i = 3.77 MJ), Δχ² = 15.5 (16.1 with free phase). Scrambling the period on the same star gives a maximum of 12.9 (0 of 37 trials exceed the real value). None of 25 G-matched control stars exceed it either (maximum 10.7). The signal is present in both early (6.0) and late (16.8) halves. True mass 5.4 MJ (16–84%: 4.0–8.1).
- **Blind search (group C).** The design was frozen before any fit: 823 hosts with G < 13, ϖ > 5 mas, not in ESA's tables and with no NSS entry, and one G- and parallax-matched control each. The statistic is max(ΔlnL_orbit − 8, ΔlnL_jerk − 4), and the threshold is the 99th percentile of controls. One change was logged before the host results were read: controls with an NSS entry were dropped, to match the host selection. **Threshold 197.6; 2 hosts pass. Ross 458 is a known M0.5+M7 binary, and Kapteyn's star is perspective acceleration.** Hosts are much quieter than controls (stat > 10 in 2.6% of hosts vs 13.8% of controls), so the 21 post-hoc hosts above 10 are listed only as leads, with explanations where known.

## Measured

| Object | Gaia DR4 | Group | P (d) | a0 (mas) | i (°) | Mass (MJ) | Statistic |
|---|---|---|---|---|---|---|---|
| TOI-1260 outer | 1053809778428567680 | A | 1585 | 0.134 | 89.4 | ≈3.0 | ΔlnL 65.7; RV trend +26 ± 4 m/s/yr |
| TOI-1533 outer | 1998672961158273024 | A | 2290 | 0.321 | 89.4 | 9.1 | ΔlnL 127 |
| K2-284 outer | 3413793491812093824 | A | 1683 | 0.220 | 90.3 | 6.6 | ΔlnL 69.7 |
| TIC 390586021 outer | 6181420703109363712 | A | 828 | 0.172 | 94.5 | 9.1 | ΔlnL 54.6 |
| HD 35759 b | 287622247440034688 | B | 82.47 | — | 152 | 5.4 (4.0–8.1) | Δχ² 15.5 |
| HIP 63242 b | 5858576597131420288 | B | 124.6 | — | — | < 11.4 (95%) | — |
| HD 112987 b | 1686015735900416128 | B | 555.0 | — | — | < 10.2 (95%) | — |
| TIC 279401253 c | 5110565749968529024 | B | 155.3 | — | — | < 10.5 (95%) | — |
| 7 CMa b | 2939555954757140736 | B | 735.1 | — | — | < 2.3 (95%) | ESA excluded host |
| gam Psc b | 2658974606111913600 | B | 555.1 | — | — | < 3.1 (95%) | ESA excluded host |

All 62 objects (10 in group A, 31 in group B, 21 in group C) are in `catalog.csv`, with 16/50/84/95% masses, controls and notes. The DR4 status of all 4,355 hosts is in `census_hosts.csv`: none 3,742; ESA known-system fit 454; NSS orbit 96; NSS acceleration 59; NSS multiple 4.

## Inferred

- The archival RVs support the TOI-1260 outer companion as real and roughly Jovian (≈3 MJ for a dark companion around a 0.67 M☉ star). Its orbit is near edge-on, like the three transiting planets, which hints at a flat system. This rests on a 152-day RV window. The activity indicators also trend (FWHM −4.6σ, contrast +4.4σ), so part of the slope could come from a magnetic cycle. The decorrelated slope (+36 m/s/yr) is still consistent with the prediction.
- HD 35759 b is probably a planet with a true mass of about 5 MJ, seen at i ≈ 152° (or 28°). This is a 3–4σ hint, not a measurement.
- No new massive companions (≳ 1 mas wobble) are hiding around the 823 bright hosts that ESA did not flag. Gaia DR4's pipelines appear to have caught them already.

## Confidence

Computed from controls where possible. TOI-1260: astrometry ~2.5% false-alarm per star against field controls, then independently supported by the RV trend; judged a moderately strong candidate. HD 35759 b: 0/25 controls and 0/37 scrambles, but a single statistic near 4σ; a hint. Blind search: the null is robust, because the threshold came from matched controls before host results were read.

## Left out

- The 454 hosts ESA already fitted are not re-reported. Neither are RV planets with a strong but non-period-specific signal (BD+37 3172 b's apparent 20 MJ fails the same-star period scramble; eps Ind A b and HIP 10090 b are trends) or Kepler-93 c (period unknown).
- TOI-1130's ~955-day wobble, found blind (a0 0.13 mas; predicted |dRV/dt| 109 (30–243) m/s/yr vs the 181 ± 8 m/s/yr of Korth et al. 2023), is already published by Dai, Wang & Li 2026 (arXiv:2612.10883). It is listed in group C only.
- Group C hosts whose Gaia image parameters indicate a blend (WASP-85 A, TOI-5143, WASP-2, WASP-131) are listed with that flag. They are not counted as companions.

## Open questions

- More RVs of TOI-1260 over 2027–2028 would settle the outer orbit: the DR4 orbit predicts a K ≈ 80 m/s curve with a 4.4-year period. A joint RV + DR4 fit would give a true mass.
- An RV re-analysis of HD 35759 combined with the DR4 epoch data, or Gaia DR5, would test the ~5 MJ hint.
- **Note for the hunt:** all 10 planets reported as first-time true masses in `hd-22781-b-and-six-gaia-dr4-true-masses` are already in ESA's `rv_constrained_single_systems` (9) or `rv_constrained_multiple_systems` (1) tables, 5 also in `rv_combined_orbital_solutions`, with similar masses (e.g. HD 22781 b: ESA 15.3 MJ, i = 111.6°; entry 14.7 MJ, 109.3°). Details are in `hd22781_entry_vs_esa_tables.csv`.

## Reproduce

Code: `epochfit.py` plus the scripts in the linked repository branch (`hunts/dr4-known-hosts/`). Epoch files come from Gaia DataLink (`RETRIEVAL_TYPE=EPOCH_ASTROMETRY`, `DATA_STRUCTURE=DATAMODEL_GAIA`). `verify.py` recomputes the TOI-1260 RV slope and the census counts from the attached files, offline and with the standard library only. AI disclosure: the analysis code and text were drafted with Claude (Anthropic) under the author's direction.

## Corrections
