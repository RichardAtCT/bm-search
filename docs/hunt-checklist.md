# Checklist for a new Skydex hunt (from the December 2026 review)

Lessons from the CatWISE, wide-companion, Gaia DR4 known-host, Milky Way satellite and sednoid
searches. Each item names the incident that taught it.

## Before any search code

1. **Check what ESA (or the survey team) already fitted.** Gaia DR4 ships derived tables
   (`nss_*`, `rv_constrained_*`, `gaia_exoplanet_candidates`, `vari_compact_companion`, ...).
   The known-host census nearly re-reported 454 ESA fits; another Skydex entry did re-report 10.
2. **Read the hunt's existing Skydex entries and audits**, not only `llms.txt`: clone
   macrogrants/skydex and grep `findings/` for the hunt id, the objects and the method. Audits there
   are often the strongest prior art (example: `gaia-dr4-compact-object-claims-audit`).
3. **Search arXiv for the last 4 weeks by method and by object**, and the GitHub/Zenodo work of other
   Skydex contributors. The CatWISE entry missed Honaker et al. 2026 (posted a week earlier).
4. **Write the preregistration first** (sample, controls, statistic, threshold, what is reported).

## Data access

5. **Pass MAXREC and treat any result at a row cap as truncated** (`common.check_row_cap`). ESA's
   Gaia sync endpoint returned exactly 50,000 rows and GAVO 20,000 with no error; 767 MW-satellite
   tests used truncated cones before this was caught.
6. Cache every query with its text and a timestamp; never re-query when a cache exists.

## Statistics

7. **Controls must match the sample on everything that selected it** (the known-host blind search
   had to drop NSS controls after the fact). Report the control result next to every candidate.
8. **Count the trials.** A per-object p of 1/26 is expected once among 31 objects (HD 35759 b).
9. **Model correlated noise before quoting a trend.** The TOI-1260 RV slope was 6 sigma with white
   noise and about 1 sigma with a stellar-activity Gaussian process (`hunts/dr4-known-hosts/scripts/toi1260_rv_gp.py`).
   The same applies to TESS light curves: spots and detrending make and erase ellipsoidal signals.
10. **Comparison regions must lie inside the data** (MW-satellite comparison apertures ran past the
    Gaia cone edge). Test a statistic on simulated empty fields: its p-values should be uniform.
11. Report end-to-end completeness, not the first stage's (the satellite imaging stage found ~1.0 of
    bright fakes, the Gaia stage passed 27/62 known systems).

## Before posting

12. Claim headlines carry the weakest link: "consistent with", not "supports", unless an independent
    test with its own control says so.
13. Every candidate list is checked against the newest version of each catalogue, the hunt's Skydex
    entries, and the last month of arXiv on the posting day.

## Notes for the ellipsoidal-variable hunt (TESS + Gaia)

- The hunt is crowded: 16 Skydex entries in `ellipsoidal-compact-companions` plus audits by 2026-12-20.
  `gaia-dr4-vari-compact-companion-three-refutations` finds 58.7% of the 6,224 `vari_compact_companion`
  rows are already NSS eclipsing binaries and no unpublished candidate survives its vetting;
  `gaia-compact-companion-mass-ratios-overstated` shows the DR3/DR4 minimum mass ratios used magnitude
  amplitudes in a flux relation; one entry was withdrawn after the companion turned out to be a W UMa
  overcontact binary already solved in `nss_two_body_orbit`. ESA's own paper: Pawlak et al. 2026, arXiv:2612.27483.
- DR3 precedent: spectroscopic follow-up of 14 Gaia DR3 ellipsoidal candidates found no compact object
  (Nagarajan et al. 2023, arXiv:2304.07324); spotted contact binaries mimic the signal.
- Reusable here: `common.cached_query`/`check_row_cap`, the freeze check (`prereg_is_frozen`), matched
  controls (field stars with the same G, colour and crowding, run through identical code), the
  epoch-astrometry fitter `hunts/dr4-known-hosts/src/epochfit.py` (an ellipsoidal binary at P < 50 d
  should show no astrometric orbit; a wobble of the photocentre argues for a luminous companion), and
  the GP trend test above.
- Risky: TESS 21" pixels blend neighbours (check Gaia sources within 1' and the centroid motion);
  QLP/SPOC detrending can remove or create ellipsoidal power at P > a few days; mass ratios need the
  flux (not magnitude) amplitude and a radius from Gaia, and are upper-tail sensitive to inclination.
  A niche with less competition: an ensemble result (occurrence rate or null with injected signals)
  rather than another single-object compact-companion claim.
