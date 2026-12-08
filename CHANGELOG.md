# Changelog

Decisions, deviations from SPEC.md, and (after the freeze) every change that
affects the test run, with the reason.

## 2026-12-08 — initial build (before any real data; nothing frozen)

### Environment
- The cloud session that built this could not reach IRSA, the Gaia archive, Zenodo,
  SIMBAD or unwise.me (network policy). Everything was built and tested on synthetic
  data (`make demo`). Column names were checked against the CatWISE2020 SIS / IRSA
  column page and the Gaia DR3 data model by web lookup; `query_catwise.py` also
  checks them against IRSA's TAP_SCHEMA before the first real query.

### Decisions
- **`select.py` is named `src/select_candidates.py`.** A module named `select` in
  `src/` shadows Python's standard-library `select`, which `subprocess` imports.
- **CatWISE positions used:** `ra_pm, dec_pm` (motion-fit solution, epoch MJD 57170
  per the SIS), not the stationary `ra, dec`. The query's spatial constraint uses
  `ra, dec` (indexed); the difference is < 1″ for all but the fastest movers.
- **CatWISE `pmra` is treated as μα* = μα cos δ** (Marocco et al. 2021 adopt that notation).
- **Pre-filter keeps W1 non-detections** (`w1mpro IS NULL`) so W1-faint T/Y dwarfs
  survive; W1 dropouts count as red in the colour cut.
- **Motion S/N includes a systematic floor** of 0.02″/yr per component, added in
  quadrature, because of the uncorrected per-tile CatWISE2020 motion offsets
  (typically ≤ 40 mas/yr, Marocco et al. 2021 §3.3.1). The per-tile correction table
  was not retrievable from this session; applying it is an open item.
- **Gaia "ordinary star" rejection** only when the Gaia match agrees with CatWISE on
  motion: parallax S/N ≥ 5 and M_G < 13.0, or G−RP < 1.0. Matches whose motion
  disagrees are kept and flagged `gaia_pm_mismatch` (vet labels them "bad astrometry").
- **Stated limits** for recovery use the reference list's W2 and motion (CatWISE
  values as fallback), so the limits don't depend on the pipeline's own measurements.
- **Reference-list matching:** positions moved to the CatWISE epoch, radius 3″ + 1 yr
  of motion; a second pass widens the radius to the full epoch gap but requires the
  CatWISE motion to agree. UltracoolSheet `ra_j2000_formula` is **assumed** to be at
  epoch J2000.0 (open question). Backyard Worlds positions come from the CatWISE
  designation (truncated, ~0.1–0.2″).
- **Misses outside the pre-filter:** `truth.py` runs a small unfiltered CatWISE cone
  per missed known object to say whether it failed the motion S/N or colour pre-filter,
  or has no CatWISE detection.
- **False positives:** automatic labels (bad astrometry from Gaia, ordinary star from
  SIMBAD) are proposals; image artefact and blend need the eye check (`eye_label` in
  `vet_notes.csv`, which the report prefers when filled).
- **unWISE cutouts:** coadds for `allwise, neo2, neo4, neo6` in W1/W2 as a PNG strip
  per candidate; not time-resolved unTimely epochs.

### Open questions
- Which two fields (Richard to choose; `make propose-fields` gives counts).
- Starting cuts in `config/pipeline.yaml` are SPEC's proposals plus the choices above;
  tune on the dev field, then freeze.
- Epoch of UltracoolSheet `ra_j2000_formula`; units of its `pm*_formula` (assumed mas/yr).
- Whether to apply the CatWISE2020 per-tile motion correction (Marocco et al. 2021 Table 1).
