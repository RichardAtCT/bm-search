# Audit of the hot-Jupiter "3x Gaia DR4 acceleration excess" (Skydex entry gaia-dr4-hot-jupiter-outer-giant-companions)

Pre-registration `prereg/audit.md`, frozen 2026-12-20 10:36 UTC (commit 9f806e9). Results 2026-12-20.

## Headline

The entry's 3x excess is reproducible but it is not an excess around hot Jupiters. Against field stars on the same patch of
sky (same Gaia scanning, same G, colour and parallax), hot-Jupiter (HJ) hosts have about half the field rate of Gaia DR4
acceleration solutions and small-planet (SP) hosts about a fifth. The HJ/SP ratio comes from Kepler and K2 small-planet hosts:
among TESS discoveries alone, HJ and SP hosts have the same rate (0.74 vs 0.73 of field). Of the 10 "brand-new" accelerators,
our own fit reproduces all 10, but two already had published hints (TOI-1842, WASP-46) and the Silver orbit TOI-3693 is not
reproduced.

## Replication (exploratory, before the freeze)

- Entry's matching (1:1 in G, log d, BP-RP): our median over 20 matchings 26 vs 5 accelerations in 522 pairs (entry: 30 vs 10 in 486).
- The matched SP hosts are 55% Kepler, |ecliptic latitude| 62 vs 36 deg, 52 vs 36 Gaia visibility periods.
- The entry's own summary.json already shows HJ hosts below 5:1 field stars (27/513 vs 227/2,565).

## Test A (primary): each class against its own field stars

5 controls per host within 2 deg, |dG| < 0.4, |dBP-RP| < 0.1, parallax within 20% (NSS parallax used where DR4 nulls
gaia_source.parallax). 2,804 of 3,082 hosts have controls (13,280 controls).

| class | n | flag | observed | expected from field | O/E | 95% CI |
|---|---:|---|---:|---:|---:|---|
| HJ | 642 | acceleration | 26 | 54.4 | 0.48 | 0.31-0.68 |
| SP | 2,162 | acceleration | 23 | 129.9 | 0.18 | 0.11-0.26 |
| HJ | 642 | orbit | 13 | 89.8 | 0.15 | 0.07-0.22 |
| SP | 2,162 | orbit | 32 | 195.3 | 0.16 | 0.11-0.22 |
| HJ | 642 | resolved pair | 61 | 55.4 | 1.10 | 0.83-1.44 |
| SP | 2,162 | resolved pair | 93 | 137.5 | 0.68 | 0.54-0.83 |
| HJ | 642 | any NSS | 96 | 186.0 | 0.52 | 0.42-0.62 |
| SP | 2,162 | any NSS | 142 | 440.3 | 0.32 | 0.27-0.38 |

Pre-registered decision for accelerations: **neither "SP deficit" nor "HJ excess"**: both classes are below field (p < 1e-4 each),
SP more so. The entry's ratio is a ratio of two deficits.

## Test B (descriptive): same survey

| subset | n | acc O/E | any-NSS O/E |
|---|---:|---|---|
| TESS HJ | 188 | 0.74 (0.37-1.26), 13 obs | 0.55 |
| TESS SP | 222 | 0.73 (0.32-1.37), 10 obs | 0.50 |
| Kepler+K2 HJ | 72 | 0.00, 0 obs | 0.31 |
| Kepler+K2 SP | 1,933 | 0.11 (0.06-0.18), 13 obs | 0.30 |
| ground-survey HJ | 321 | 0.39 (0.17-0.64), 11 obs | 0.50 |
| SP with RV mass | 167 | 0.18 | 0.17 |
| SP radius only | 1,995 | 0.18 | 0.34 |

TESS HJ vs TESS SP directly: 13/188 vs 10/222, Fisher p = 0.20. Seven subsets; ~0.35 expected at p < 0.05 by chance.

## Test C: our epoch fit (jerk model vs single star), G <= 13, d <= 400 pc, first control per host

Frozen thresholds (99th and 95th percentile of controls) are dlnL = 183 and 100: the field tail is unresolved binaries.
Hosts above: HJ 0/302 and 0/302, SP 0/425 and 1/425; controls above: 4+4 and 19+18. Hosts are far quieter than field
stars; HJ and SP hosts do not differ at these thresholds.

Exploratory (not pre-registered, `scripts/10_testC_explore.py`): at weak levels HJ hosts exceed SP hosts
(dlnL > 5: 49/302 vs 35/425, p = 7e-4; dlnL > 10: 22 vs 12, p = 0.005; dlnL > 20: 8 vs 8, p = 0.33). Within TESS,
dlnL > 5: HJ 20/95, SP 19/186. Controls exceed both at every level. A weak, low-amplitude HJ-host excess is possible,
but HJ and SP hosts in this test are not matched to each other (only to field), so this is a lead for a matched test.

## Test D: the 10 Gold accelerators and TOI-3693

`out/testD_gold.csv`. Our fit reproduces all 10 ESA accelerations (dlnL_acc 7.7-40.8). None has a DR4 source within 5" other
than a background star (TOI-6016). Notes:
- TOI-1842: the discovery paper already reports a marginal positive RV drift from a possible outer companion (Wittenmyer et al. 2022, arXiv:2112.00198). Not "brand-new".
- WASP-46: CORALIE sees an 800-1500 d RV signal and attributes it to activity (arXiv:2610.25152). Prior hint.
- TOI-4201: discovery RV trend -0.8 +- 5 m/s/yr (Gan et al. 2023): any companion must accelerate the star mostly in the sky plane.
- TOI-4492: WDS lists a 0.5" near-equal pair (TDT2388, one 1991 Tycho measure); NESSI, SAI speckle and PHARO AO found no companion (arXiv:2607.19756). Likely spurious entry.
- TOI-3693 (Silver, P = 708 d): not reproduced; our blind scan prefers P = 163 d with dlnL_orb = 15.8, far below any threshold.
- Acceleration alone gives M_min(r) proportional to r^2; at 20 AU every Gold system is above 30 M_Jup and most above 80 M_Jup, at separations (0.05-0.2") below Gaia DR4 resolution and often below speckle limits. Labels: TOI-1842, WASP-46 "known hint"; TOI-3693 "not reproduced"; the other 8 "planetary or brown dwarf possible, stellar not excluded".
- Entry hygiene: frontmatter identifiers for TOI-4201, TOI-1842 and TOI-1268 do not match the source ids in its own CSV.

## Data traps worth telling others

- NEA `gaia_dr4_id` is empty for 600 planets and the gaps fall on accelerating stars: filling with DR3 ids raises host accelerations 92 -> 240.
- DR4 nulls gaia_source.parallax for 83% of acceleration solutions: field controls selected by parallax silently drop accelerators.

## What this does and does not show

Transit hosts of every kind are depleted in Gaia companions relative to field stars, as expected from survey vetting
(blends, dilution, validation against close companions) and from binary suppression of planets. The entry's comparison
group (mostly Kepler small-planet hosts) is the most depleted. This does not rule out a real HJ outer-companion excess
(RV surveys find ~50% of HJ have outer companions); it shows this DR4 NSS comparison cannot measure it.
