# Milky Way satellite search in Legacy Surveys DR11 south: rules fixed before candidate review

Written 2026-12-15, before any imaging peak outside known systems was inspected or tested with Gaia.
Tuning so far used only: Reticulum II (one tile), fake-satellite injections, and the sky density of
peaks (no positions looked at beyond the two brightest field peaks, used to find a merge bug).

## Data
- Legacy Surveys DR11 south sweeps 11.0 (NERSC), TYPE = PSF, S/N > 3 in g and r, dereddened AB g, r.
- Masked: MASKBITS 1 (BRIGHT), 11 (MEDIUM), 12 (GALAXY), 13 (CLUSTER).
- Footprint: nside-32 HEALPix pixels with >30% of area in bricks of psfdepth_g >= 24.0 and psfdepth_r >= 23.5;
  |b| > 15 deg; excluding 12 deg around the LMC, 8 deg around the SMC, 3 deg around M31, 10 deg around the Sgr core.
  6,472 pixels, 21,700 deg^2.

## Imaging stage (matched filter)
- Isochrone: MIST v1.2, [Fe/H] = -2.0, 12.6 Gyr, DECam AB. Colour window sqrt(0.1^2 + (2 sigma_gr)^2), max 0.3.
- 16 < g < 23.5. Distance moduli 16.0-23.0 in 0.5 steps. Top-hat apertures 1.5', 3', 6', 12'.
  Background from an annulus max(15', 3 r_ap) to twice that, corrected for coverage (2' cells with >= 1 source).
- Significance: one-sided Poisson tail probability expressed as Gaussian sigma.
- Peaks from all distance/aperture maps merged friends-of-friends within 3'; an object keeps its most significant entry.
- Threshold for the Gaia stage: merged significance >= 5.5.

## Known-system mask
An object is "known" if within max(0.2 deg, 2 r_h) of: LVDB (git 611cc0e, 2026-12-14; dwarf_mw, gc_mw_new,
gc_ambiguous, gc_harris, dwarf_all), the eight Gaia DR4 passes of Wechsler (2026, arXiv:2612.17300), or Eridanus VI.

## Gaia DR4 stage (same pass rule as Wechsler 2026, plus a DR11 colour selection)
- Stars: DR11 isochrone-selected at the object's distance modulus, g < 21.8, matched to Gaia DR4 within 1".
- Gaia cuts: RUWE < 1.4; parallax - 1/D < 3 sigma; |mu - mu_reflex| < 400 km/s / (4.74 D) + 3 sigma_mu.
- Aperture radius clip(2 x search aperture, 3', 12'). N_sel = count; N_grp = largest group agreeing with one member at chi2 < 4.61
  (covariances plus 10 km/s intrinsic).
- 300 comparison apertures uniformly in the 0.25-0.75 deg annulus. p = (1 + number >= candidate)/301.
- PASS: p_sel <= 0.01 and p_grp <= 0.01.
- Null control: the same test on imaging peaks with 4.5 <= sig < 5.0 outside known systems (field peaks) gives the
  false-pass rate. Known-system recovery: LVDB systems in the footprint with literature distance and r_h.

## Vetting of passes (in this order, all reported)
1. Gaia DR4 quasar/galaxy classifications and DR11 morphology of the co-moving members.
2. Galaxy clusters within 3' (VizieR: Wen+2012/2024, redMaPPer, Zou+2021) and NED/SIMBAD within 5'.
3. Legacy Survey image cutout.
4. arXiv/ADS/Skydex search by position and name.
A survivor is a candidate (lead), never a discovery.

## Amendment 1 (2026-12-15, from the field-peak control only, before any candidate was tested)
The first 120 field peaks gave 3 passes (2.5%). One was a single Gaia star where all 300 comparison
apertures had zero (p = 1/301 by construction). PASS now also requires N_grp >= 4.
One field pass (77.47, -26.56; DM 16, 46 vs 11 co-moving) lies 3.4 deg from NGC 1904 (M79, DM ~15.6) and is
probably its extratidal debris; passes within 5 deg of a Harris globular cluster at a similar distance are flagged, not dropped.

## Amendment 2 (2026-12-15 ~16:40 UTC): data bug fix, no rule change
Gaia cone queries were silently truncated by the TAP services: the ESA archive's synchronous endpoint returned
exactly 50,000 rows and the GAVO `gaia.dr4lite` mirror defaults to MAXREC = 20,000. 769 cached cones were
truncated; they fed 767 candidate tests (25 old passes among them), 2 known-system tests and 0 field controls.
All were deleted and re-run with MAXREC = 400,000 (any result reaching MAXREC now counts as a failure). Dense
cones that hit the mirror's ~20 s synchronous time limit are split into 7 half-radius circles (recursively), with
duplicates removed; on a test field this returns the identical 11,235 sources as the single query.
Re-run known systems: Rubin-GC1 now passes (p 0.007), Sagittarius II still passes. Known pass: 27/62.
Order of the remaining Gaia tests: |b| > 25 first, then compact apertures (< 12') at |b| < 25, then 12' at |b| < 25.
Field-control false-pass rate by latitude: 2/29 at |b| < 20, 2/13 at 20-25, 0/16 at 25-30, 3/242 at |b| > 30.
