# Pre-registered thresholds (version 3)

STATUS: FROZEN

## Version 3 extension: three more held-out fields, frozen 2026-12-09 ~08:50 UTC on Richard's decision ("Yes, run 3 fields plus lead clean-up")

No change to cuts or code: `config/pipeline.yaml` is byte-identical to version 3 (sha256 below).
The only change is three new `role: test` entries in `config/fields.yaml`, so the held-out sample
grows beyond the 48 known objects of test, test2 and test3. Fields were chosen by the test3 rule
before any query: the richest unused grid fields from `make propose-fields` (UltracoolSheet +
Schneider 2026) with |b| > 30°, |ecliptic latitude| 9–29°, no overlap with dev/test/test2/test3
or with each other.

| role | RA (deg) | Dec (deg) | radius (deg) | area (deg²) | Galactic b | ecliptic lat | known inside limits |
|---|---|---|---|---|---|---|---|
| test4 | 12.631579 | +18.0 | 5.642 | 99.9 | −44.9 | +11.6 | 16 |
| test5 | 353.898305 | +12.0 | 5.642 | 99.9 | −46.8 | +13.4 | 16 |
| test6 | 164.210526 | +18.0 | 5.642 | 99.9 | +62.1 | +10.4 | 16 |

Richard noted (2026-12-09) that the 80% figure is arbitrary; results will be reported as recovery
against W2 brightness and motion, pooled over all held-out fields, with the 80% line for reference only.

## Version 3: frozen 2026-12-09 ~07:30 UTC on Richard's decision ("train on our two new tests and then try on another untouched bit of sky")

Trained on dev + test + test2 (49 known L/T/Y inside limits; `src/tune_multi.py`,
`out/training/tune_multi.csv`): 45/49 = 92% recovered, 1.18 unknown survivors per deg².
Changes from version 2 (everything else below is unchanged):

| setting | v2 | v3 |
|---|---|---|
| W1−W2 cut | ≥ 0.15 | ≥ 0.10 |
| motion S/N | ≥ 8 | ≥ 7 |
| bright-star halo | reject inside halo of any G ≤ 15 star | reject only if also G(neighbour) < W2(source) |

Held-out field, never queried before this freeze, chosen by the same rule as test2:

| role | RA (deg) | Dec (deg) | radius (deg) | area (deg²) | Galactic b | ecliptic lat |
|---|---|---|---|---|---|---|
| test3 | 54.0 | +6.0 | 5.642 | 99.9 | −38.2 | −13.0 |

Success number unchanged: ≥ 80% of known L/T/Y inside the limits (W2 8.0–15.5, motion ≥ 0.1″/yr).

## Version 2 record (superseded)

## Version 2: retest, frozen 2026-12-09 ~05:40 UTC on Richard's approval ("Go for it.")

The first frozen run (version 1, commit c514c02, field `test`) recovered 9/12 = 75%: a fail.
Version 2 makes exactly one change, decided after that run and checked on the dev field only
(dev unchanged: 18/18, 77 unknowns):

- `cc_flags_clean`: `0+` -> `[0Pp]+`. AllWISE W2/W1 persistence (latent-image) flags, copied into
  CatWISE2020's `cc_flags`, no longer reject a source. CatWISE's own `ab_flags` must still be clean.

It is scored on a **new held-out field, `test2`**, never queried before this freeze. The old
`test` field is spent: it is not re-scored as a test. All other cuts and success numbers below
are unchanged from version 1.

| role | RA (deg) | Dec (deg) | radius (deg) | area (deg²) | Galactic b | ecliptic lat |
|---|---|---|---|---|---|---|
| test2 | 213.559322 | +12.0 | 5.642 | 99.9 | +65.4 | +23.9 |

test2 was picked by rule, not by its contents: the candidate grid field (`make propose-fields`)
with the most known L/T/Y inside the limits (19) among fields with |b| > 30°, |ecliptic latitude|
9–29°, and no overlap with dev or test.

## Version 1 record

Frozen on 2026-12-09 at 04:51 UTC, on Richard's approval in the project thread ("Let's do it!"),
after dev-field tuning only. The test field had not been queried or looked at, and neither
had its reference-list contents, beyond the counts from `make propose-fields` used to choose
the fields. Any later change to cuts or code that affects the test run goes in `CHANGELOG.md`
with the reason.

config/pipeline.yaml sha256: c985b66e339ba5c0982d373afe06cb8ec0e2209b3c4a6c275322be5747edb607
config/fields.yaml sha256: e51897081241ee6e5eccafbc2a58113bd56b28e3be45d89ec78947e706acd717

## Fields (chosen by Richard, 2026-12-08)

| role | RA (deg) | Dec (deg) | radius (deg) | area (deg²) | Galactic b | ecliptic lat |
|---|---|---|---|---|---|---|
| dev  | 159.230769 | +30.0 | 5.642 | 99.9 | +60.4 | +19.7 |
| test | 6.315789   | −18.0 | 5.642 | 99.9 | −79.1 | −19.0 |

## Pre-filter (archive query)

Motion S/N ≥ 3 and (W1−W2 ≥ 0.1 or W1 missing).

## Cuts (config/pipeline.yaml is authoritative; hash above)

| cut | value |
|---|---|
| total motion | ≥ 0.1″/yr |
| motion S/N | ≥ 8 (no systematic floor) |
| W1−W2 | ≥ 0.15 (W1 missing counts as red) |
| W2 | 8.0 ≤ W2 ≤ 15.5 |
| W2 S/N | ≥ 10 |
| ab_flags / cc_flags | ab: all zeros; cc: zeros or persistence P/p (v2); blank cc_flags = no AllWISE counterpart = clean |
| nb / na | ≤ 2 / 0 |
| Gaia star rejection | motion-consistent 5-parameter match with ϖ/σ ≥ 5 and M_G < 14.5, or G−RP < 1.0; or a match within 2.5″ with ϖ/σ ≥ 10 and M_G < 14.5 whatever its motion |
| bright-star halo | reject inside 12″ × 10^(0.2 (14 − G)) of a Gaia star with G ≤ 15 (own counterpart excluded) |
| chain | reject if ≥ 2 other survivors within 600″ whose W1−W2 is within 0.5 mag |

Vetting (labels only, not cuts): SIMBAD cone (CfA mirror), unWISE cutouts; `image artefact`
proposed when W2 gradient S/N > 10, peak S/N < 8, or W1 concentration < 0.3.

## Success numbers

- **Recovery:** at least **80%** of known L/T/Y dwarfs (UltracoolSheet v2.1.0 + Schneider et al. 2026)
  inside the stated limits, W2 ≤ 15.5 (and ≥ 8.0) and motion ≥ 0.1″/yr, using the reference
  list's own W2 and motion.
- **False positives per deg²:** measured and reported, each labelled (bad astrometry, image
  artefact, blend, ordinary star). Automatic labels are proposals until checked by eye.
- **Misses:** every missed known object has a reason (`out/test/misses.csv`).
- **Unlisted candidates:** listed with cutouts and a note; leads, not discoveries.

Dev-field result at freeze, for reference: 18/18 recovered inside limits, 77 unknown survivors.

## Code version

Version 1: c514c02. Version 2: the commit that adds the version 2 section; its git hash is written into
`out/test/metrics.json` and the report by `report.py`.
