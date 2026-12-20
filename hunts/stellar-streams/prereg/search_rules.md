# Preregistration: deep DR11 matched-filter search for distant stellar streams

Skydex hunt `new-stellar-streams`. Richard Atkinson (independent researcher), analysis run with Claude
(Anthropic) as a coding and analysis assistant. Drafted and tuned on the development region 2026-12-20.
**Status: FROZEN 2026-12-20 12:05Z (approved by Richard). Any later change goes in `CHANGELOG.md` with the reason.**

Note: before the freeze, step A (control filters only, held-out sky) was started; it does not involve the
on-isochrone filter or the targeted tracks.

## Question

Are there stellar streams at 20–50 kpc in the Legacy Surveys DR11 south footprint that proper-motion searches
(Ferguson & Shipp 2026, "Wayfinding", arXiv:2612.11672: Gaia DR4 + DELVE DR3, main sequence only to ~20 kpc)
and the spectroscopic searches on Skydex cannot reach? And do the two Skydex candidates **Serpens-24** and
**CorBor-Serpens** show the main-sequence-turnoff populations that their published giant counts predict?

## Prior art

Shipp et al. 2018 (DES matched filter); Ferguson & Shipp 2026 (Wayfinding, 18 candidates + 3 extensions,
mostly 9–22 kpc); Pélissier et al. 2026 (Euclid DR1, arXiv:2612.13301, 10 candidates 11–37 kpc in the DES
area); Shipp et al. 2026 (Beas, arXiv:2612.06135); Burdett et al. 2026 (Sutlej, arXiv:2611.29794);
Skydex entries in this hunt (Serpens-24, CorBor-Serpens, DESI/Gaia/RR Lyrae nulls); galstreams (141 tracks).

## Data

- Legacy Surveys DR11 south sweeps (1,323 sweeps touching |b| > 20°). Stars: `TYPE == PSF`, S/N > 3 in g and r,
  dereddened with `MW_TRANSMISSION`, no BRIGHT/GALAXY/CLUSTER mask bit, 17 < g₀ < 23.2.
- DR11 south randoms (`randoms-south-1-0`, `1-1`; 5,000 deg⁻²) give coverage, depth, seeing and E(B−V) per
  nside-512 pixel.
- MIST v1.2 DECam isochrone, [Fe/H] = −2.0, 12.6 Gyr. A star is on the filter at distance modulus DM if its
  g−r lies within w = min(√(0.06² + (2σ_gr)²), 0.25) of the isochrone at M_g = g₀ − DM.
- DM grid 16.0, 16.5, …, 18.5 (16–50 kpc). Novelty is claimed only for best-DM ≥ 16.5.
- Control filters ("red1", "red2"): the same isochrone shifted by +0.20 and +0.35 mag in g−r.
- Template ("comp"): stars in the same magnitude range that fail the on-isochrone filter at every DM.

## Footprint

Pixels with coverage ≥ 0.5, 5σ depth g ≥ 24.0 and r ≥ 23.5, E(B−V) < 0.15, **|b| > 30°**, outside: LMC (20°),
SMC (12°), every LVDB Milky Way satellite, globular cluster and Local Group dwarf (radius max(5 r_h, 0.3°)),
and 44 large nearby galaxies (`config/masks.csv`).

## Statistic (`src/finder.py`, `src/run_search.py`, `TEMPLATE=comp`)

1. Patches: one per nside-4 pixel holding usable sky, radius 18°; a segment belongs to the patch whose
   nside-4 pixel contains its midpoint.
2. Trial strips: angles every 2°, full width w ∈ {0.25°, 0.6°}, length L ∈ {8°, 16°}; two side bands of
   width w at a gap of w/2. With C the template counts: r = N_side / C_side, μ = r C_on,
   Z = (N_on − μ) / √(μ + rμ + (C_on/C_side)² N_side + (r C_on/C_side)² C_side). Strips need ≥ 70% usable pixels.
3. Along-track uniformity: the strip is cut into quarters; ≥ 3 quarters must have Z_q ≥ 1 and no quarter may
   hold more than 50% of the excess (rejects compact clumps: galaxies, clusters, globular clusters).
4. Segments with Z ≥ 4.5 are merged (poles within 10°, midpoint within 1° of the group's great circle and
   within (L₁ + L₂)/2 of its midpoint); a group keeps its maximum-Z segment.
5. Contrast veto: Z_on − Z_ctrl ≥ 2, Z_ctrl = the largest control-filter segment (any DM) overlapping the group.
6. Sagittarius zone (|B_Sgr| < 12°, pole (l, b) = (273.75°, −13.46°)): searched but reported separately and
   excluded from the threshold calibration.

## Threshold (fixed before the on-isochrone held-out run is looked at)

Step A: run only the control filters on the held-out footprint. Step B: Z_thr is the smallest value at which
(control groups above Z_thr that are not known streams and not in the Sagittarius zone) / 2 ≤ 3, i.e. at most
~3 expected false on-isochrone candidates over the whole held-out footprint. Step C: commit Z_thr, then run
the on-isochrone filter. (On the development region the same rule with ≤ 2 control groups gave Z_thr = 8.1.)

## Development region (used for all tuning)

RA 300°–30°, Dec −65° to −20°. Settings tuned there: template statistic (instead of smoothed backgrounds
with depth/seeing regression, which left ±5–10% survey patterns), |b| > 30°, Magellanic and galaxy masks,
uniformity test, widths/lengths. Development result with these settings: no unknown on-isochrone group above
Z_thr = 8.1; recovered ATLAS-Aliqa Uma, Tucana III, Phoenix, Murrumbidgee/Orinoco, New-25; missed Indus,
Ravi, Turbio, Molonglo, Orphan-Chenab, Elqui (Z 4.8–5.8), Mfolozi and Ravi ext. (Wayfinding, 7.3–7.6).

## Completeness

Known streams (galstreams with ≥ 5° inside the footprint at DM 15.75–18.75, Wayfinding, Euclid DR1) reported
for development and held-out sky. Injections: ≥ 400 synthetic streams (L 8°/16°, Gaussian σ 0.1/0.25/0.5°,
DM 16.25–18.75, μ_V 32–36.5 mag arcsec⁻² averaged over the FWHM band, MIST + Kroupa IMF, photometric errors
from local depth) in the development region; completeness vs μ_V and DM at the frozen Z_thr.

Development-region injection result (400 trials, Z_thr = 8.1; `results/inj_dev_v3.csv`): recovered fraction
0.43–0.82 at μ_V 32–33 (rising with DM), 0.04–0.09 at 33–34, ≤ 0.04 fainter. 50% completeness is near μ_V ≈ 33.

## Candidate vetting (every candidate, reported whatever it shows)

Novelty (galstreams, Wayfinding, Euclid DR1, Beas, Sutlej, Skydex entries, LVDB, SIMBAD, arXiv on posting day);
systematics (track vs depth, seeing, E(B−V) and survey boundaries); DM consistency across the grid; Gaia DR4
proper-motion coherence of isochrone-selected G < 20.5 stars on the track vs side strips (informative only).
Unconfirmed candidates are called "photometric stream candidates", never "new streams".

## Targeted tests: Serpens-24 and CorBor-Serpens (`src/track_test.py`, `src/predict_msto.py`)

- Tracks: Serpens-24 from the authors' published orbit model (`orbit_model.csv`), RA 208–244°, DM from the
  orbit (≈16.95), σ_φ2 = 0.8°. CorBor-Serpens from a MWPotential2014 orbit through the published 6D median
  (RA 236.71, Dec 21.55, 20.16 kpc, μ = (−0.94, −3.057) mas/yr, v_r = 37.4 km/s), RA 229.75–247.64°, DM
  following the orbit, σ_φ2 = 0.49°. Masks as above plus the Pal 5 tails (galstreams track ± 1°).
- Statistic: Poisson fit of the on-isochrone star count profile across the track, n(φ2) = quadratic background
  + A·Gaussian(0, σ_φ2), |φ2| ≤ 8°, area-corrected; the same for both control filters; also σ = 0.5°.
- Prediction (made before looking): selected stars per giant from the SSP (33.0 at DM 16.95, 35.2 at DM 16.52),
  times the published Gaia giant excess (Serpens-24: ON 30 vs OFF 4 → 26 ± 5.8; CorBor-Serpens: ALL 6 vs 1 →
  5 ± 2.6). Predicted excess ≥ 857 ± 192 (Serpens-24) and ≥ 176 ± 93 (CorBor-Serpens) stars; "≥" because the
  published giant selections are incomplete. Reported: observed excess, Z, observed/predicted, and the
  injection-calibrated 95% upper limit if not detected. A result well below the prediction is reported as
  tension, not as a refutation (the giant excess could include non-members).

## What gets reported

Every on-isochrone group above Z_thr with its control values; the control groups; known-stream recovery;
injection completeness; both targeted tests; the development-region numbers; and a null if nothing survives.
