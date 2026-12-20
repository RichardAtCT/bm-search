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

## 2026-12-08: fixes from the independent review (still before any real data)

A fresh reviewer session read the repo and `prereg/` (SPEC's "separate reviewer"). Findings and fixes:

| # | finding | fix |
|---|---|---|
| 1 | A 2-parameter Gaia neighbour (no motion) within 3″ could reject a real brown dwarf as an "ordinary star" | Gaia rejection now needs a 5-parameter Gaia motion that agrees with CatWISE; test added |
| 2 | Test-field guard could be bypassed (new field name, `role: dev` over test sky, other `BM_FIELDS`); freeze checked only the marker text | Guard refuses any field overlapping a `role: test` field in the committed `config/fields.yaml`; freeze needs the exact marker line, sha256 of `pipeline.yaml` and `fields.yaml` in `thresholds.md`, and clean `config/ src/ prereg/`; tests added |
| 3 | Gaia `source_id` lost precision through float64 | nullable Int64; test added |
| 4 | Backyard Worlds table could drop out silently on unexpected column names | required columns and MRT motion units checked, row counts printed |
| 5 | Duplicate reference rows (cross-list or binary components) counted twice | known rows sharing one CatWISE counterpart collapsed (`also_matched` keeps the names); test added |
| 6 | Reference objects without a motion matched only at 3″ | third pass moves CatWISE sources back to the reference epoch with CatWISE motions; test added |
| 7 | SIMBAD PM*/HPM*/LM* with no spectral type labelled "ordinary star"; first row not nearest | sorted by separation; "ordinary star" only for SpT earlier than M5; other stars labelled `check` (not a false positive) |
| 8 | TAP results could be truncated and then cached | OVERFLOW raises before caching; Gaia queries always async with explicit `maxrec` |
| 9 | Flag cut assumed 4-character `cc_flags` | clean = full match of `0+`, any length |
| 10 | bytes columns decoded only if the first row was bytes | decoded element-wise; test added |
| 11 | Wide or much brighter Gaia neighbour with different motion became an automatic false positive | labelled `check` unless sep ≤ 1″ and Gaia not much brighter |
| 12 | Cumulative unWISE coadds barely show motion | docstring corrected; notes carry a WiseView link for time-resolved epochs |
| 13 | Field edge: query used the stationary position, membership the motion-fit one | queries cover field + 0.02°, membership decided on `ra_pm, dec_pm` for every list |
| 14 | pm = 0 passes the pre-filter | harmless (later cuts remove it); left as is |

Also removed the `clean-derived` make target, whose `rm -rf $(BM_OUT)/*` was unsafe if the variable were empty.

## 2026-12-08 — first contact with real data (no field chosen, nothing frozen)

Checks run on a 0.05° scratch area round 2MASS J0415−0935 (T8), which is in
neither candidate field, plus the reference lists. No dev or test field data touched.

- **Network:** IRSA TAP, Gaia TAP, Zenodo, arXiv and unwise.me reachable from the
  "Full net" environment. CatWISE columns pass the TAP_SCHEMA check; Gaia query works.
- **Units confirmed on real data:** CatWISE pmra/pmdec for the T8 come back as
  +2.34, +0.53 (arcsec/yr), matching its literature motion of about 2.2″/yr.
- **UltracoolSheet epoch resolved:** `ra/dec_j2000_formula` are at epoch J2000.0 and
  `pm*_formula` are mas/yr. Propagating `*_epoch_P1` back to J2000 with those motions
  fits fast movers (|μδ| > 300 mas/yr) to a median 0.15″, against 5.0″ with no motion.
- **Schneider et al. 2026 table:** taken from the arXiv e-print source
  (`Table1.mrt` in arXiv:2604.01323), saved to `data/external/schneider2026_table1.txt`.
  3,086 L/T rows load with no missing positions, motions or W2.
- **Bug fix, flags cut:** `cc_flags` in CatWISE2020 is copied from AllWISE and is
  blank when there is no AllWISE counterpart, which is common for fast movers. Blank
  was treated as flagged; it now counts as clean. Test added.
- **Bug fix, scoring:** CatWISE split the T8 into four rows (nb=3). Scoring matched a
  known object to its nearest row only, so the other rows would have been counted as
  unknown candidates, and recovery depended on which row happened to be nearest. Now
  every matching row belongs to the known object, it is recovered if any row survives,
  and `n_catwise_rows` is recorded. Test added.
- **For dev-field tuning (not changed):** all four rows of that T8 fail `max_nb: 1`.
  The blend cut may cost the fastest, nearest objects; check on the dev field.

## 2026-12-08 — fields chosen

Richard chose pair 1 from `make propose-fields` (unchanged after merging the review fixes):
dev at RA 159.2308°, Dec +30° and test at RA 6.3158°, Dec −18°, both radius 5.642° (~100 deg²).
Dev: b = +60.4°, ecliptic latitude +19.7°, 23 known L/T inside limits. Test: b = −79.1°,
ecliptic latitude −19.0°, 24 inside limits. The review-fix merge kept both the reviewer's
flag pattern (`0+`) and blank `cc_flags` counting as clean, and the reviewer's pass-3
matching and duplicate collapse alongside the split-row scoring.

## 2026-12-08 — dev-field run and tuning (dev field only; test field untouched; NOT frozen)

Data: 160,971 pre-filtered CatWISE sources in the dev field, 8,308 with a Gaia DR3 match.
32 known L/T/Y in the field (UltracoolSheet + Schneider 2026).

**Starting cuts** (SPEC proposals): 3 of 23 recovered inside limits, 1,120 unknown survivors.
Why: most known objects in this field are early L dwarfs (L0–L2) with W1−W2 = 0.2–0.35, below
the 0.4 colour cut; and the unknowns were dominated by faint (W2 16–16.5) sources with
motion S/N 5–6, i.e. noise in the faint tail.

**Changes, each checked on the dev field** (`src/tune_grid.py` writes `out/dev/tune_grid.csv`):

| cut | was | now | why |
|---|---|---|---|
| `w1w2_min` | 0.4 | 0.2 | early L dwarfs have W1−W2 ≈ 0.2–0.4; at 0.4 recovery is capped far below 80% |
| `w2_max` (stated limit) | 16.5 | 15.5 | unknowns pile up at W2 > 15.5; fake-object completeness falls from ~97% to ~5% across 15.5 |
| `pm_snr_min` | 5 | 8 | removes most noise movers; no known object lost at W2 ≤ 15.5 |
| `pm_sys_floor_arcsec_yr` | 0.02 | 0.0 | with S/N ≥ 8 the floor cost 2 known L dwarfs and removed few unknowns |
| `max_nb` | 1 | 2 | CatWISE fits fast movers with extra components; nb ≤ 1 lost known objects |
| `w2_min` (new) | none | 8.0 | saturated stars (W2 4–7) had nonsense motions and survived |
| `gaia_abs_g_star_max` | 13.0 | 14.5 | late-M dwarfs (M_G 13–14.5, G−RP ≈ 1.4) survived; known L0s here have M_G ≥ 15.3 |
| close-Gaia rule (new) | none | sep ≤ 2.5″, ϖ/σ ≥ 10, M_G < 14.5 → star even if motions disagree | bright fast M dwarfs whose CatWISE motion is off by 0.1–0.5″/yr |
| chain cut (new) | none | ≥ 2 other survivors within 600″ → artefact | ~80 very red (W1−W2 ≈ 1.9) "movers" laid along lines near RA 153–155°: a solar-system object's trail |

**Result with these cuts (dev):** 15 of 18 recovered inside limits (83%, 68% interval 73–90%),
16 of 32 overall; 58 unknown survivors (0.58 per deg²): 30 leads, 15 known UCDs in SIMBAD
but not in the reference lists, 10 to check, 3 bad astrometry. All 3 misses inside the limits
are early L dwarfs with W1−W2 = 0.18, lost at the 0.2 pre-filter.

**Caveat:** 18 objects is a small sample; 83% is one object above the 80% target. The test field
(24 inside the old limits) could easily land below 80% by chance.

Other fixes:
- SIMBAD's Strasbourg TAP service returned 404 (site down); switched to the CfA mirror
  `simbad.cfa.harvard.edu/simbad/sim-tap`.
- `report.py`: error bars crashed when recovery was exactly 0 or 1 (Wilson bound rounding); clipped.

## 2026-12-08 (night) — second dev tuning pass (dev only; test field untouched; NOT frozen)

Aim: a safer margin above 80% and fewer unknowns without fitting the 18 dev objects.

| change | was | now | evidence |
|---|---|---|---|
| `query.prefilter_w1w2` | 0.2 | 0.1 | 3 dev misses were early L dwarfs at W1−W2 = 0.18. Dev re-downloaded (193,042 sources); old tiles kept in `data/raw/archive_prefilter02/` |
| `w1w2_min` | 0.2 | 0.15 | **Independent of dev:** UltracoolSheet L/T/Y at \|b\| > 30°, W2 ≤ 15.5, μ ≥ 0.1″/yr, outside both fields (1,131 objects): 98.7% have W1−W2 ≥ 0.15 vs 93.5% ≥ 0.2. Backyard Worlds, same selection (788): 96.8% vs 87.8% |
| bright-neighbour halo cut (new) | none | reject if within 12″ × 10^(0.2 (14 − G)) of a Gaia star with G ≤ 15 (own counterpart excluded) | 11 of the top-ranked unknowns sat 5–12″ from G = 11–15 stars; the closest known dwarf is 3.6 halo radii away. Computed in `crossmatch_gaia.py` (`bright_nb_*` columns); test added |
| chain cut | any neighbour | neighbours count only if W1−W2 within 0.5 mag | the colour-blind chain cut removed a real L0.5 (J101715.05+295158.0) lying on the asteroid trail (trail members have W1−W2 ≈ 1.9); test added |
| `vet.py` image flags (new) | none | auto label `image artefact` when the W2 background gradient S/N > 10, peak S/N < 8 at the position, or W1 concentration < 0.3 | on dev all 18 known dwarfs have gradient S/N < 1, peak S/N > 17 and concentration 0.56–0.97; flagged: 4 bright-star halos/empty positions, 3 resolved galaxies. Proposals only; Richard confirms by eye. Test added |

**Dev result:** 18 of 18 recovered inside limits (100%); 77 unknown survivors (0.77 per deg²):
27 leads, 22 ultracool dwarfs in SIMBAD but not in the reference lists, 18 to check,
7 image artefacts, 2 bad astrometry, 1 ordinary star.

**Overfitting caveat:** 100% on the field the cuts were tuned on is optimistic by construction.
The colour cut is supported by the all-sky lists above; the fake-object test gives ~97–100%
completeness for W2 ≤ 15, μ ≥ 0.15″/yr (84–98% at μ 0.10–0.15″/yr). At W2 15–15.5 it is
17% for μ 0.10–0.15″/yr, 91% for 0.15–0.25″/yr and 96–98% above. A test-field recovery in the high 80s to low 90s would
be consistent with this.

## 2026-12-09 — test-field run (frozen at c514c02; nothing changed after the freeze)

Run once with the frozen settings. No cut or code was changed after seeing these results.

- **Recovery inside limits: 9 / 12 = 75%** (68% interval 61–85%). **Below the 80% target: fail.**
  Raw: 11 of 30 known L/T/Y in the field recovered.
- Survivors: 78 (11 known, 67 unknown = 0.67 per deg²). Automatic labels for the unknowns:
  38 leads, 20 to check, 5 image artefacts, 2 bad astrometry, 2 known ultracool dwarfs in SIMBAD.
  Proposed false positives: 7 = 0.07 per deg² (none confirmed by eye yet).
- The three misses inside the limits:
  - WISEA J002050.25−151913.1 (L6, W2 14.06): `cc_flags = 00P0`, an AllWISE W2 persistence
    (latent image) flag; CatWISE's own `ab_flags` were clean.
  - WISEPC J000849.76−173922.6 (T6, W2 15.02): 0.56 halo radii from a G = 5.3 star;
    `ab_flags = H0`, `cc_flags = hh00`. Genuinely contaminated by the bright star.
  - J002508.78−133046.5 (L0.5, W2 15.22): CatWISE motion S/N 6.2 < 8.
- Only 12 known objects were inside the limits (vs 18 on dev): one miss moves recovery by 8
  percentage points, so the test cannot tell 75% from 85% with any confidence.
- Post-hoc observation, NOT applied: 2 of 3 misses were flag-driven. Treating AllWISE `cc_flags`
  persistence flags (`P`/`p`) as clean would have recovered the L6 (10/12 = 83%). Any such change
  needs a new pre-registration and a fresh held-out field; it cannot be scored on this field.

## 2026-12-09 — version 2 pre-registration and retest field (Richard approved)

- `cc_flags_clean` `0+` -> `[0Pp]+`: AllWISE persistence flags no longer reject. Reason: the v1 test
  miss WISEA J002050.25−151913.1 (L6) was rejected only by an AllWISE `P` flag while CatWISE's own
  artefact flags were clean. Checked on dev: no change (18/18, 77 unknowns). 244 of 193,042 dev
  pre-filtered sources carry P/p.
- New held-out field `test2` (RA 213.559°, Dec +12°), chosen by rule (see `prereg/thresholds.md`).
  The v1 `test` field is spent and is not re-scored as a test.

## 2026-12-09 — version 2 retest on `test2` (frozen at ffe1513; nothing changed after)

- **Recovery inside limits: 14 / 19 = 74%. Below the 80% target: fail.** Raw: see `out/test2/metrics.json`.
- Survivors: 85 (16 known, 69 unknown = 0.69 per deg²). Automatic labels for the unknowns: 36 leads, 17 known
  ultracool dwarfs in SIMBAD, 10 to check, 5 image artefacts, 1 bad astrometry (proposed false positives
  0.06 per deg²; none confirmed by eye).
- The five misses inside the limits:
  - GD 165B (L3, W2 13.3): bright-star halo cut. It is the wide companion of the white dwarf GD 165 (G 14.3,
    0.39 halo radii away), so the halo cut removes companions close to their host star.
  - SDSS J142257.15+082752.1 (L2, W2 13.0): bright-star halo cut, 0.52 halo radii from a G = 5.0 star.
  - SDSS J141011.14+132900.8 (L4, W2 15.0): W1−W2 = 0.145, just below the 0.15 colour cut.
  - ULAS J141756.22+133045.8 (T5, W2 14.8): motion S/N 7.8, just below 8.
  - J142913.90+124730.7 (L8.5, W2 15.4): CatWISE motion below 0.1″/yr (reference list motion 0.107″/yr).
- **Both held-out fields together: 23 / 31 = 74%.** Dev gave 18/18, so dev tuning was optimistic.
  Across the 8 held-out misses: 3 are bright-star effects (halo cut or halo flags), 3 sit just across
  a threshold (colour, motion S/N, motion), and 2 are flag-driven (one fixed in v2, which recovered
  no further objects on test2 because no test2 object carried P/p flags).
- No further change made. Any v3 needs Richard's decision, a new pre-registration and another unused field.

## 2026-12-09 — version 3 begins (Richard's decision: train on the spent test fields, then test on a fresh one)

- `test` and `test2` are now `role: dev` (training data). Their v1/v2 scores stand as recorded above;
  they are no longer held out. Version 3 is tuned on dev + test + test2 (49 known inside limits) and
  will be scored once on a new, unqueried field.
- `prereg/thresholds.md` v2 is superseded; the pipeline counts as unfrozen until the v3 freeze.
- New: `src/tune_multi.py` (training-set grid over several dev fields), and an optional
  `bright_nb_max_g_minus_w2` for the halo cut (neighbour must be brighter in G than the source in W2).

## 2026-12-09 — version 3 frozen

Trained on dev + test + test2 (`out/training/tune_multi.csv`). Chosen: W1−W2 ≥ 0.10 (was 0.15),
motion S/N ≥ 7 (was 8), halo cut only when the neighbour's G is brighter than the source's W2.
Training: 45/49 = 92% (v2 settings on the same fields: 42/49 = 86%), unknowns 1.18 per deg² (v2: 0.71).
The relative halo rule alone recovered GD 165B for +2 unknowns across 300 deg². The looser colour and
motion cuts trade ~0.5 extra unknowns per deg² for +2 known. Remaining training misses: a T6 and an L2
beside G ≈ 5 stars, an L0.5 at motion S/N 6.2, an L8.5 whose CatWISE motion is below 0.1″/yr.
New held-out field `test3` (RA 54°, Dec +6°). About 63 untouched non-overlapping 100 deg² fields remain
on the |b| > 36° grid (33 with ≥ 12 known inside the limits).

## 2026-12-09 — version 3 test on `test3` (frozen at 9f0f82f; nothing changed after)

- **Recovery inside limits: 13 / 17 = 76%. Below the 80% target: fail.**
- Survivors: 169 (14 known, 155 unknown = 1.55 per deg²). Automatic labels: 107 leads, 18 image
  artefacts, 15 to check, 9 bad astrometry, 5 known ultracool dwarfs in SIMBAD, 1 ordinary star
  (proposed false positives 0.28 per deg²; none confirmed by eye). This field is at lower latitude
  (b = −38°) than the training fields, and has more unknowns.
- The four misses inside the limits:
  - J035638.97+080722.1 (L7.5, W2 14.98): CatWISE motion 0.097″/yr, just under 0.1 (list: 0.106).
  - WISEA J032838.73+015517.7 (L5 blue, W2 14.46): CatWISE splits it into several rows (nb = 3);
    the rows fail the blend or W2 cuts.
  - ULAS J032920.22+043024.5 (T5, W2 15.24): motion S/N 5.6 < 7.
  - J033026.33+100315.0 (L2.5, W2 15.46): motion S/N 6.2 < 7.
- **All three held-out runs (v1, v2, v3): 36 / 48 = 75%**, each between 74% and 76%. Training-field
  scores (100%, then 92%) did not carry over. Descriptive only, not a re-score: across the same three
  held-out runs, recovery among known objects with W2 ≤ 15.0 was 30/37 = 81%, and with W2 ≤ 14.5 it was
  24/28 = 86%. Most misses are faint (W2 > 15), where CatWISE motions are too uncertain.

## 2026-12-09 — v4 development (not frozen)

Richard approved the next-steps plan (more held-out fields on frozen v3 in another
thread; v4 here). test3 is spent and becomes training data. Fields test4-test6 belong
to the other thread's frozen-v3 run and are listed as role: test only so this branch
cannot touch them. v4 was tuned on dev + test + test2 + test3 only.

### Changes
- **Gaia DR4** (`gaiadr4.gaia_source`, released 2026-12-02) replaces DR3. Column names
  checked against the Gaia TAP schema; `ref_epoch` is 2017.5 (checked by query), so
  `epochs.gaia_jyear` is 2017.5 and CatWISE positions are moved to J2017.5 before the
  match. DR4 results are cached in `data/raw/gaia_dr4/`. Matches flagged
  `unreliable_astrometry` never reject a source (`gaia_skip_unreliable`).
- **Bright-neighbour search by magnitude bin.** DR4 includes stars brighter than G = 3;
  one search radius for all bright stars ran out of memory (14 GB) on `test`.
- **unTimely motions** (`src/untimely_pm.py`, new `make untimely` step): sources inside
  the W2 limits that fail CatWISE's motion cuts but move >= 0.03"/yr get a fresh
  straight-line fit to their W1 + W2 unTimely positions (Meisner et al. 2023, 16 epochs
  per band, 2010-2020). A source passes the motion cuts if that fit gives >= 0.1"/yr
  with S/N >= `ut_pm_snr_min` from >= 8 epoch-band detections. W2 alone rescued 1 of
  the motion misses; adding W1 roughly doubled the motion S/N for early L dwarfs.
- **Companion channel:** a source inside a bright star's halo is kept, and marked
  `possible_companion`, when its CatWISE motion matches the host's Gaia motion
  (host >= 0.05"/yr, difference <= max(0.05"/yr, 20% of the host motion)).
- **Motion S/N cut back to 8** (v3: 7), because the unTimely rescue now covers the
  borderline sources the looser cut was letting through.

### Training result (four fields, 400 deg², `out/training/tune_multi.csv`)
| setting | recovered inside limits | unknown survivors per deg² |
|---|---|---|
| v3 cuts on DR4 | 58/66 (87.9%) | 1.32 |
| v4: pm S/N 8 + unTimely S/N 5 + companions (chosen) | 59/66 (89.4%) | 1.24 |
| looser: pm S/N 7 + unTimely S/N 5 | 60/66 (90.9%) | 1.50 |

The gain is one or two objects out of 66, within the noise. The companion channel
recovered no extra known objects on training (it keeps about one extra source per
field). The remaining training misses: two near G~5 stars (not companions), two
L dwarfs whose motion is still too weak, one W2 > 15.5 blend, one AllWISE flag.

## 2026-12-09 (afternoon) — v4 retrained on seven fields (not frozen)

The other thread ran frozen v3 once on test4-test6 (7/16, 15/16, 12/16; all six v3
held-out fields 47/65 = 72%). Those fields are spent and were added to v4 training:
dev, test, test2, test3, test4, test5, test6 = 700 deg², 114 known L/T/Y inside limits.
Richard chose to wait for that result before freezing; nothing is frozen.

### Further changes (from the seven-field misses)
- **AllWISE halo flags (H/h in `cc_flags`) count as clean.** cc_flags is copied from
  AllWISE (2010 positions); 4 of 17 misses were L dwarfs flagged only `h`. Real
  bright-star halos are still caught by our own Gaia halo cut. CatWISE's `ab_flags`
  stay strict.
- **Fast movers may be 3-way blends** (`max_nb_fast: 3` for motion >= 0.5"/yr). Three
  misses were fast movers (0.9-1.8"/yr) that CatWISE split into nb = 3.

### Seven-field training result (`out/training/tune_multi.csv`)
| setting | recovered inside limits | unknown survivors per deg² |
|---|---|---|
| v3 cuts on DR4 | 93/114 (81.6%) | 1.53 |
| v4 before these two changes | 97/114 (85.1%) | 1.47 |
| **v4 now (chosen)** | **102/114 (89.5%)** | **1.49** |

Caveat: the two new rules were chosen after looking at the training misses, so the
training number flatters them; only the fresh fields can say how much is real.
Remaining misses (12): 3 near bright stars (one is the companion NLTT 26746B's
neighbour case), 3 weak motions, 2 blends, 1 chain cut, 1 W2 just past 15.5, 1 not in
the pre-filtered download, 1 CatWISE-flagged T6 next to a G = 5.4 star.

## 2026-12-09 (evening) — v4 held-out result (frozen e9f6a73, no changes after freeze)

test7 12/15, test8 15/15, test9 11/15: **38/45 = 84%** (68% interval 78-89%), against 72%
(47/65) for frozen v3 on six held-out fields. Recovery is flat with brightness (W2 15-15.5:
8/10). False positives 0.33 per deg² (v3: 0.06-0.28). Two of the seven misses are a pair of
real L dwarfs 8' apart removed by the chain cut. Details: `out/v4_heldout/summary.md`.
test7-test9 are now spent.

## 2026-12-10: v4 survey over 80 fresh fields (frozen v4 unchanged)

- Preregistered in prereg/v4-survey.md (fields config/fields_survey.yaml) before any query; ran
  frozen v4 (e9f6a73) on all 80 fields. No cut or selection code changed.
- Added post-selection tools only: tools/vet_survey_leads.py (lead vetting), tools/survey_summary.py,
  tools/gaia_split_fill.py (dense Gaia tiles fetched in strips, cached under the original query).
- Result: 721/895 = 81% known recovered over 7,994 deg2; 8,722 leads, 64 red point-like movers,
  7 with Gaia DR4 parallaxes (48-93 pc). See out/v4_survey/summary.md.

## 2026-12-10: version 5 draft (not frozen), from the independent audit

- All 90 earlier fields are now training data (config/fields_v5.yaml); test7-test9 marked spent
  in config/fields.yaml. 12 held-out fields h01-h12 at 20 < |b| < 36 proposed by a fixed random
  rule before any v5 tuning (tools/propose_v5_fields.py).
- Chain cut counts objects (rows within 15") instead of rows: fast movers split by CatWISE were
  deleted as chains (audit finding 1). Training: 861 -> 878 of 1,054.
- Bright-star halo: fast movers (>= 0.5"/yr, S/N >= 20) with their own motion are kept. -> 886.
- Cold channel: W1-W2 >= 1.2 to W2 16.0 at S/N >= 7. -> 892, plus 12 fainter T dwarfs.
- Freeze check now also hashes the active fields file (BM_FIELDS).
- Vetting rewritten (tools/vet_v5.py) and calibrated on known dwarfs; cold-lead triage with
  LS DR10/NSC DR2/VHS (tools/triage_cold_leads.py). The v4 survey leads were re-vetted with both.
- prereg/thresholds.md no longer reads FROZEN (v4 superseded); v5 plan in prereg/v5-draft.md.

## 2026-12-10: v5 draft: unTimely motions for every red source, tried and not adopted

Richard chose to try this before freezing v5. New `query_catwise.py --red` (red sources
to W2 16.5 with no motion pre-filter), `crossmatch_gaia.py --red` and
`untimely_pm.py --red` (W2 epoch motions, one lean cache file per coadd tile in
data/raw/untimely_red/). On the three fields richest in faint known T dwarfs, unTimely
motions passed 3/20 of them at S/N 5, against 6/20 for CatWISE motions. Not adopted;
the 90-field run was stopped after 9 queried and 3 fitted fields. Off by
`cuts.use_red_query: false`; v5 selection unchanged. Details in prereg/v5-draft.md.

## 2026-12-10: version 5 held-out result (frozen 49fa509, nothing changed after the freeze)

v5 and v4 run once on h01-h12. Recovery inside the limits: v5 70/84 = 83% (68%: 79-87%),
v4 69/84 = 82%. Cold channel 1/9 T/Y at W2 15.5-16.0. Unknowns 1.75 (v5) vs 1.55 (v4) per deg².
Misses: halo 5, chain 4, pre-filter 3, blend 2 (all L dwarfs). One strong lead,
J044322.24-083802.0 (Gaia DR4 plx 25.0 +/- 2.4 mas). h01-h12 are now spent.
Operational: h07's Gaia tiles filled with tools/gaia_split_fill.py (same rows, original query
text); oldest 6 GB of the spent fields' unTimely cache deleted for disk space (re-downloadable);
survey cuts.parquet files deleted (regenerable). Details: out/v5_heldout/summary.md.

## 2026-12-20: archive results at a row cap count as truncated (independent review)

`common.tap_query` only caught truncation when the service set query_status OVERFLOW. The
MW-satellite hunt found ESA's Gaia sync endpoint and the GAVO mirror cut results silently at
50,000 and 20,000 rows. `check_row_cap` now refuses (and does not cache) any result with
>= maxrec rows or exactly 2,000 / 20,000 / 50,000 / 100,000 / 3,000,000 rows. No selection cut
changes. Existing caches were not re-checked here (data/ is not in git): run
`python -c "import glob,pandas as pd; [print(f) for f in glob.glob('data/raw/**/*.parquet', recursive=True) if len(pd.read_parquet(f)) in (2000,20000,50000,100000,3000000)]"`
on the machine that holds data/raw to confirm none of the v4/v5 tiles hit a cap.
