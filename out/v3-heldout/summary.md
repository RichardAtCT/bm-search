# Frozen v3 on more untouched sky, plus lead clean-up (9 Dec 2026)

## What was run
The v3 pipeline ran unchanged (pipeline.yaml is byte-identical to the v3 freeze) on three new fields. I picked them with the same rule as test3, before running any query on them. The pre-registration was extended and committed before the run, in commit 381684b on branch `claude/project-thread-sf045m`.

| field | centre (RA, Dec) | known brown dwarfs found inside the limits |
|---|---|---|
| test3 (earlier) | 54, +6 | 13/17 |
| test4 | 12.6, +18 | 7/16 |
| test5 | 353.9, +12 | 15/16 |
| test6 | 164.2, +18 | 12/16 |
| **all four v3 held-out fields** | | **47/65 = 72%** |

## Recovery against brightness
![recovery vs W2](recovery_by_w2_pooled.png)

- W2 ≤ 15 (the brighter objects): **41/51 = 80%**.
- W2 15 to 15.5 (the faintest): **6/14 = 43%**.

The drop is all at the faint end. Above that, recovery is flat at about 80%, from the brightest objects down to W2 = 15.

## Why the 18 were missed
| reason | count |
|---|---|
| image-quality flag or blended fit in CatWISE | 7 |
| motion signal-to-noise too low, or motion just under 0.1″/yr | 6 |
| next to a bright star (halo cut) | 2 |
| "chain" cut (meant for asteroid trails) | 1 |
| colour just under the pre-filter | 1 |
| CatWISE W2 just fainter than the limit | 1 |

Flags and blends are now the largest group. In the first three tests, faint motions were the largest.

**test4 is an outlier.** It found 7 of 16 and kept 308 unknown survivors, against about 100 in the other fields. Many of them sit in three CatWISE tiles (0176p196, 0174p181, 0161p212). That points to a problem in those tiles rather than a sky full of brown dwarfs. Without test4, the other three fields give 40/49 = 82%.

## Lead clean-up (labels only, not cuts)
`tools/clean_leads.py` checked all 706 "lead" or "check" survivors across the seven fields run so far. Each one was compared with:
- Gaia DR4, released on 2 December, for a distance and brightness;
- near-infrared J brightness and shape, from UKIDSS, VHS or 2MASS;
- two lists published since our reference lists: the Karpov et al. 2025 unTimely movers and the SPHEREx library (Gagné et al. 2026).

| verdict | count | meaning |
|---|---|---|
| drop | 92 | Gaia DR4 distance says an ordinary star |
| late M | 99 | a nearby late-M dwarf: very cool, but probably a star, not a brown dwarf |
| weak | 167 | galaxy-like shape in near-infrared images, or colours off the brown dwarf track |
| keep | 313 | no evidence against it (often just no extra data) |
| strong | 35 | Gaia DR4 distance and brightness fit an L dwarf, or another list already types it as L or T |

The 20 best of the 35 either have a Gaia DR4 absolute G ≥ 16.5 or carry an L/T type from SPHEREx or Karpov. Most are probably already known to SPHEREx or the literature, so they're not new. They are still leads, not discoveries. All results are in `leads_checked.csv`.

## Caveats
- SIMBAD was down during the vetting: the main service returned 404 and the Harvard mirror timed out. So test4 to test6 were vetted without SIMBAD, using `tools/vet_without_simbad.py`, which skips only that lookup. Their "lead" labels therefore include objects SIMBAD would have recognised. The recovery numbers do not depend on SIMBAD.
- Spectral types from SPHEREx and Karpov are automatic or photometric estimates, not confirmations.
- Fields test3 to test6 are now spent as held-out fields.
