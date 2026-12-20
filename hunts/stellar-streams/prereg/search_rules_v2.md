# Preregistration v2: deeper DR11 search for distant stellar streams (weighted matched filter + Gaia DR4 cleaning)

Skydex hunt `new-stellar-streams`. Richard Atkinson (independent researcher), analysis run with Claude
(Anthropic) as a coding and analysis assistant. Drafted and tuned on the development region 2026-12-20.
**Status: DRAFT, not frozen. Freezing needs Richard's approval. Any change after freezing goes in `CHANGELOG.md`.**

Note: while waiting for approval, step A (control filters only, held-out sky) is being computed but not looked at;
it does not use the on-isochrone filter or the targeted tracks.

## Why a second search

The frozen v1 search (`search_rules.md`, result `results/summary.md`) was null: no unknown stream brighter than
about μ_V ≈ 33 mag arcsec⁻² at 16–50 kpc in 12,310 deg² of held-out DR11 south sky. Its sensitivity was set by
±5–10% survey patterns in the star counts and by the hard isochrone cut, which counts every selected star the
same whatever its colour distance from the isochrone or the background density at its place in the CMD. v2 changes
the statistic, not the sky:

1. **Weighted CMD matched filter** (Rockosi et al. 2002 style): each star gets weight S/B, the ratio of an old
   metal-poor population's CMD density (convolved with that star's colour error) to the observed background CMD
   density, inside v1's window.
2. **Gaia DR4 foreground cleaning**: stars with a Gaia DR4 counterpart that are significantly nearer than the
   trial distance, or move faster than a halo star at that distance could, are removed (per distance modulus).
3. **Template with the filter's magnitude profile**: the systematics template (stars outside every on-isochrone
   window) is weighted per 0.1-mag bin so that it has the same magnitude distribution as the filter.

**Caveat on independence:** the held-out sky is the same as v1's, and v1's held-out result is known. What protects
v2 is the same as in v1: every setting is fixed on the development region, the threshold comes from colour
controls before the on-isochrone held-out run, and everything is frozen first.

## Question

Does a weighted, Gaia-cleaned matched filter reach fainter streams than v1 at 16–50 kpc in DR11 south, and does it
find any unknown stream? Wayfinding (Ferguson & Shipp 2026, arXiv:2612.11672; Gaia DR4 + DELVE DR3, main sequence
to ~20 kpc) is the main overlapping work: a match to any Wayfinding candidate is reported as a recovery, not as new.

## Data

As v1, plus:
- Stars: `TYPE == PSF`, S/N > 3 in g and r, no BRIGHT/GALAXY/CLUSTER bit, 17 < g₀ < 23.5 (v1: 23.2).
- Gaia DR4 (`gaiadr4.gaia_source`, ESA archive, G < 21), matched to DR11 stars within 1″. Queries cached in
  `data/raw/gaia_dr4/` with query text, service and timestamp (`src/gaia_dr4_fetch.py`).
- Footprint, masks, regions, DM grid (16.0–18.5 step 0.5), isochrone (MIST v1.2 [Fe/H] = −2, 12.6 Gyr), controls
  (+0.20, +0.35 mag in g−r) exactly as v1.

## Weights (`src/mf.py`, tables from `src/mf_tables.py`, development region only)

- S_k(M_g, g−r, σ): Hess density of the MIST population with a Kroupa IMF, 0.05 mag × 0.01 mag bins, smoothed by
  0.05 mag in M_g and by σ_eff = √(0.02² + σ²) in colour, σ = the star's colour error (12 bins, 0.01–0.32).
- B(g, g−r): observed Hess density of clean PSF stars in the development region (|b| > 30°, outside LMC/SMC),
  0.1 × 0.01 mag bins, smoothed (1, 3 bins), floored at 5% of its median over 17 < g < 23.5, −0.2 < g−r < 1.2.
- w = S/B inside v1's hard window (|Δ(g−r)| < min(√(0.06² + (2σ)²), 0.25)), else 0; capped at 20× the median
  weight of on-window dev stars at DM 17 (0.25% of stars are capped).
- Template weight v_k,DM(g) = (Σ filter weights)/(number of template stars) per 0.1-mag bin over the dev region,
  for stars that fail every on-isochrone window; both after Gaia cleaning at that DM.

## Gaia DR4 cleaning (per DM, `mf.gaia_keep`)

A star with a DR4 match is removed if ϖ − 1/d > 3σ_ϖ + 0.03 mas, or if its proper motion differs from the solar
reflex motion at distance d (astropy Galactocentric defaults) by more than 400 km/s / (4.74 d) + 3σ_μ. Stars
without a DR4 match are kept. Injected stars are assumed to pass. On the development region this removes 57%
(DM 16) to 89% (DM 18.5) of DR4-matched stars.

## Statistic (`src/finder_v2.py`, `src/run_search_v2.py`)

Same patches, trial strips (angles every 2°, widths 0.25°/0.6°, lengths 8°/16°), side bands, usable-pixel rules,
quarter uniformity test, merging, contrast veto (Z_on − Z_ctrl ≥ 2) and Sagittarius-zone rule as v1. With W, W2 the
filter weight sums and sums of squares and T, T2 the template's: r = W_side/T_side, μ = r T_on,
Z = (W_on − μ)/√(W2_on + (T_on/T_side)² W2_side + r² T2_on + (r T_on/T_side)² T2_side).

## Threshold (fixed before the on-isochrone held-out run is looked at)

As v1: step A runs only the two control filters on the held-out footprint; Z_thr is the smallest value with
(unknown, non-Sagittarius control groups above Z_thr)/2 ≤ 3; commit it; then run the on-isochrone filter.

## Development-region results (tuning)

Same DR11 + Gaia data, same footprint (one randoms file), same finder geometry; each statistic gets its own
control-derived threshold (≤ 2 unknown, non-Sagittarius control groups above it in the dev region):

| | v1 hard cuts (g₀ < 23.5) | v2 weighted + Gaia DR4 |
|---|---|---|
| Control-derived dev threshold | 10.54 | 5.68 |
| Known streams recovered (of 17 in footprint) | 5 (AAU, Cetus-Palca/Palca, Murrumbidgee, Orinoco) | 7 (AAU, Cetus-New/Phoenix, Elqui, Murrumbidgee, Orinoco, Ravi ext.) |
| Unknown on-groups above threshold with contrast ≥ 2 | 0 | 2 outside the Sgr zone (Z 8.30 near Tucana III, 6.52 near Ravi's end), 3 in the Sgr zone |
| Injections, 50% completeness (same 400 fake streams) | μ_V ≈ 32.3 (97% at 31.5–32, 67% at 32–32.5, 37% at 32.5–33, 6% at 33–33.5) | μ_V ≈ 34.1 (94–98% at 32–33.5, 65% at 33.5–34, 44% at 34–34.5) |

Completeness is flat with distance (86–93% for μ_V < 34 at DM 16.25–17, 17–17.75, 17.75–18.75) and changes little
if the threshold is raised to 7.5 (50% near μ_V ≈ 33.9). G_FAINT = 23.5 was kept (23.2 was not separately tested;
the weights already down-weight noisy faint stars and the template carries their depth patterns).
The two unknown dev groups are development-region leads only; they are listed in `results/v2/dev_w_on_groups.csv`.

## Completeness

≥ 400 injections on the development region at the frozen settings (as v1), plus the v1 hard-cut statistic on the
same injections for a direct comparison, reported as recovered fraction vs μ_V and DM.

## Serpens-24 and CorBor-Serpens readout

Both tracks lie in held-out sky. Reported: the largest v2 on-isochrone group Z (and its control Z) that matches
≥ 40% of each published track within 1.5°, with no new prediction. v1's targeted fits are not repeated here.

## Candidate vetting and reporting

As v1 (novelty against galstreams, Wayfinding, Euclid DR1, Beas, Sutlej, Skydex, LVDB, SIMBAD, arXiv; systematics
maps; DM consistency; Gaia DR4 proper-motion coherence, informative only). Candidates are "photometric stream
candidates", never "new streams". The 34 v1 near-miss segments are being checked with Gaia in a separate thread
and are not part of this search. Reported whatever it shows: all on-groups above Z_thr with control values, control
groups, known recovery, injection completeness (v2 and v1 statistic), and a null if nothing survives.
Nothing is submitted to Skydex without Richard's approval.
