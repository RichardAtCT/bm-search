# Brown Dwarf Motion Search: Proof of Concept Spec

Source of truth for the proof of concept. A live copy is kept in Richard's Claude doc of the same name; if they differ, ask which wins.

## Purpose and success criteria

Test one thing on a small patch of sky. Can an agent-built pipeline over public WISE data find known nearby L, T and Y dwarfs from their motion and colour, with a measured false-positive rate? This comes before asking Claudestronomy for support and before claiming anything new.

On the held-out test field, with thresholds frozen in advance, the proof of concept passes if:

- **Recovery:** at least 80% of known L/T/Y dwarfs inside the pipeline's stated limits are recovered. The limits are W2 brighter than the cut and proper motion above the cut.
- **False positives:** the rate per square degree is measured and reported, and each false positive is labelled: bad astrometry, image artefact, blend, or ordinary star.
- **Misses:** every known object that is missed has a reason (outside the limits, flagged, no usable CatWISE motion, and so on).
- **Unlisted candidates:** any source that passes every cut but isn't in the reference lists or SIMBAD is listed with image cutouts and a short note. Finding none is still a valid result.

Stretch goal: a completeness curve (share of fake objects recovered against motion and W2 magnitude) from injection tests.

The 80% figure and the cuts below are starting proposals. Change them if needed, but fix them in `prereg/` before the test field is run.

## Data sources

| Source | What it gives | Access |
|---|---|---|
| CatWISE2020 (Marocco et al. 2021) | W1/W2 positions, photometry and proper motions from WISE + NEOWISE (2010–2018). 90% complete to about W1 = 17.7, W2 = 17.5 | IRSA TAP, table `catwise_2020`; or NOIRLab Astro Data Lab, `catwise2020.main` |
| Gaia DR3 | Positions, parallaxes, proper motions | ESA Gaia archive TAP, `gaiadr3.gaia_source` |
| UltracoolSheet v2.1.0 (Best et al., July 2025) | 4,000+ known ultracool dwarfs with spectral types and astrometry; WISE data already from CatWISE2020 | Zenodo CSVs, DOI 10.5281/zenodo.4169084 |
| Backyard Worlds L/T candidates (Schneider et al. 2026, AJ 171, 341; arXiv:2604.01323) | About 3,000 motion-confirmed L and T dwarf candidates with proper motions and photometry | The paper's machine-readable table |
| SIMBAD | Final check for anything else already catalogued | SIMBAD TAP |
| unWISE cutouts / WiseView | Images across epochs for checking candidates by eye | Web cutout services |

Notes:

- CatWISE proper motions are in **arcsec/yr**; Gaia's are in **mas/yr**. Convert explicitly and test the conversion.
- IRSA's column notes warn of an uncorrected systematic error in the CatWISE2020 motions. Read the Known Issues appendix of the CatWISE2020 paper before setting the motion cut.
- Get exact column names from IRSA's CatWISE column description page. Don't assume them.

## Pipeline steps

1. **Pick two fields.** Choose areas at high Galactic latitude (|b| > 30°), each about 100 square degrees: one development field and one held-out test field. Count the known L/T dwarfs in each from the reference lists before choosing, so both have enough to score against. WISE depth varies across the sky (it is deeper near the ecliptic poles), so record each field's coverage.
2. **Query CatWISE2020** in each field with a loose pre-filter to keep downloads small, for example proper-motion S/N ≥ 3 and W1−W2 ≥ 0.2. Cache the raw results (Parquet or DuckDB) with the query text and a timestamp.
3. **Cross-match to Gaia DR3.** CatWISE positions are at epoch MJD 57170 (2015.4) and Gaia DR3 at J2016.0. Move CatWISE positions forward using their own motions, then match within a few arcseconds. Keep the separations.
4. **Apply the candidate cuts.** Tune these on the development field only:
   - total proper motion ≥ threshold (start at 0.1″/yr), with motion S/N above a threshold
   - W1−W2 ≥ threshold (start at 0.4)
   - clean artefact and contamination flags
   - Gaia: keep sources with no Gaia match. Drop Gaia matches that are clearly ordinary stars (going by colour or parallax-based absolute magnitude), but keep ones consistent with an ultracool dwarf, because the brightest L dwarfs are in Gaia.
5. **Rank survivors** by reduced proper motion, H_W2 = W2 + 5 log10(μ) + 5 (μ in arcsec/yr), together with W1−W2 colour.
6. **Score against the reference lists.** Match the survivors to UltracoolSheet and Backyard Worlds, allowing for the different epochs of each list's positions. Label every survivor known or unknown, and every known object in the field recovered or missed.
7. **Check the unknowns.** Query SIMBAD, then fetch unWISE cutouts across epochs. The agent writes a short note on each; Richard then checks each one by eye.
8. **Report.** Produce recovery against W2 and against motion, false positives per square degree, a reduced-proper-motion vs colour diagram, and the list of unlisted candidates.

## Validation

- **Development vs test field.** Tune freely on the development field. Leave the test field's results and reference-list contents unopened until thresholds are frozen.
- **Write it down before running.** Put the cuts, success numbers and field coordinates in `prereg/thresholds.md`, commit, and note the git hash in the report. Only then run the test field. Log any later change or bug fix in `CHANGELOG.md` with the reason.
- **What recovery is measured against.** Known objects inside the field *and* inside the pipeline's stated limits. Also report the raw count against all known objects in the field, so the limits are visible.
- **Fake-object tests on the catalogue (stretch goal).** Generate fake sources with realistic W1/W2 magnitudes and motions, with noise drawn from real CatWISE uncertainties at those magnitudes. Run them through the cut stage and measure how many pass. Caveat: this tests the cuts only, not whether CatWISE would have detected and measured the source. Testing that properly means adding fake objects to the unWISE images, which is a later stage.
- **Null results count.** If nothing new turns up, report the limits the search reached so others know what could still have been missed.

## Agent workflow and review

- **Builder:** Claude Code. Write the science code in Python (astropy, astroquery, pyvo, pandas, DuckDB), since astronomy tooling is Python-first. Use TypeScript only if a candidate viewer is wanted later.
- **One script per step,** each reading from and writing to disk. Steps can be rerun safely, and query results are cached so reruns don't hit the archives again.
- **Separate reviewer:** a fresh Claude session given only the repo and `prereg/`, asked to find:
  - unit errors (arcsec vs mas, arcsec/yr vs mas/yr)
  - epoch handling in every cross-match
  - flag logic
  - any leak of test-field information into tuning
  - off-by-one or join errors in recovery counting
- **A person reviews too.** Claudestronomy points out that separate agents can make the same mistakes. Before the pitch, ask someone who knows the WISE data (through the Claudestronomy Signal group) to look over the method.

## Deliverables and repo layout

```
bm-search/
  README.md            what it does, how to run it, results summary
  SPEC.md              this file
  prereg/thresholds.md cuts, success numbers, field coordinates (committed before the test run)
  config/fields.yaml   development and test field definitions
  src/
    query_catwise.py
    crossmatch_gaia.py
    select.py          candidate cuts
    truth.py           reference lists + scoring
    inject.py          fake-object tests (stretch goal)
    vet.py             SIMBAD + cutouts + notes
    report.py
  data/raw/            cached query results + query text (gitignored)
  data/derived/
  out/
    metrics.json       recovery, false positives/deg², counts
    candidates.csv     every survivor, labelled known/unknown
    misses.csv         every known object missed, with reason
    recovery_by_w2.png
    rpm_diagram.png
    report.md
  CHANGELOG.md
```

Done means a single command (`make all` or equivalent) rebuilds everything in `out/` from scratch, and the reviewer session's findings are fixed or answered in `CHANGELOG.md`.

## Known pitfalls and out of scope

Pitfalls:

- **Units.** CatWISE motions are in arcsec/yr and Gaia's in mas/yr. A silent factor of 1,000 breaks everything.
- **Epochs.** A fast mover can sit several arcseconds away from its catalogued position in another list. Match on positions moved to the same epoch, or use a generous radius and then check by motion.
- **Fake movers.** Diffraction spikes, latent images, halos round bright stars and blended sources can all look like moving objects. Respect the flags and check candidates by eye.
- **Uneven depth.** WISE coverage varies across the sky, so recovery in one field doesn't carry straight over to another.
- **Leakage.** Looking at test-field results while tuning quietly invalidates the test.

Out of scope for the proof of concept:

- spectroscopy or any new telescope observations
- detection directly from images (the proof of concept works from the CatWISE catalogue)
- the coldest Y dwarfs, which are often too faint in W1 for CatWISE to measure
- announcing discoveries. Unlisted candidates are leads only.

## After the proof of concept: the Claudestronomy pitch

- Fill the placeholders in the drafted email: field size, recovery %, false positives per square degree, and the number of unlisted candidates.
- Send it to team@macrogrants.com with a link to the repo and `out/report.md`.
- **Ask for:** model credits or compute to scale up, a methods review from someone who knows WISE, and a place in the Signal group.
- **Possible next stage:** all-sky high-latitude run; fake-object tests on the unWISE images (or the unTimely time-domain catalogue); ranking Backyard Worlds candidates that still lack spectra for follow-up.
