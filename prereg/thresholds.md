# Pre-registered thresholds (version 5)

STATUS: FROZEN

## Version 5: frozen 2026-12-10 ~11:50 UTC on Richard's approval (decision card: "Freeze v5 and run h01-h12")

config/pipeline.yaml sha256: 8ffa1c1a85299629e3089599639df8e92c01eed2f67deb6b479ee4a215652d1d
config/fields.yaml sha256: c358997ea0a7c80286932ce0a710f750eb9be6a9340ea4302bcb0a0b9a2914d9
config/fields_v5.yaml sha256: 4906f8f7167085f687b580e0665414daa6129724c0f28dfc2da05720d492275d

(The freeze check reads the first match of each line in this file: these are the version 5 lines.)

Cuts: config/pipeline.yaml at commit 821c3e7 (v5: chain counts objects, halo exemption for fast
movers, cold channel W1-W2 >= 1.2 or no W1 to W2 16.0 at W2 S/N >= 7; red-source unTimely
trial off). Training on 90 spent fields: 892/1,054 inside the limits (v4 cuts 861).
Held-out fields h01-h12 in config/fields_v5.yaml, never queried before this freeze.
What is reported, the procedure and the v4 comparison: prereg/v5-draft.md. No pass/fail number.
After this point, any change that affects the h01-h12 run goes in CHANGELOG.md with the reason.

---

STATUS (version 4, superseded by the version 5 draft in prereg/v5-draft.md): was frozen

## Version 4: frozen 2026-12-09 ~14:55 UTC on Richard's approval ("Okay go with your plan": freeze v4, test once on three fresh fields)

config/pipeline.yaml sha256: 422e3606407821633eb92ce1317e358e309378d373309d99981a8f20293a63fd
config/fields.yaml sha256: c69076dae9a0c39f8c0f279de5729d7632cd956df6f2848bef21906baec8fbc0

(These two lines are the ones the freeze check reads: it takes the first match in this file.)

Trained on seven spent fields only (dev, test, test2, test3, test4, test5, test6; 700 deg²,
114 known L/T/Y inside limits): 102/114 = 89.5% recovered, 1.49 unknown survivors per deg²
(`out/training/tune_multi.csv`). The v3 cuts on the same data: 93/114 = 81.6%, 1.53 per deg².
Two of the v4 rules (AllWISE halo flags clean; fast movers allowed nb = 3) were chosen after
looking at the training misses, so the training figure is optimistic.

Changes from version 3 (details and reasons in CHANGELOG.md, 2026-12-09 entries):

| setting | v3 | v4 |
|---|---|---|
| Gaia catalogue | DR3 (J2016.0) | DR4 (J2017.5); matches flagged unreliable_astrometry never reject |
| motion S/N | >= 7 | >= 8, or unTimely W1+W2 refit: motion >= 0.1"/yr at S/N >= 5 from >= 8 epoch-band detections |
| cc_flags clean | `[0Pp]+` | `[0PpHh]+` |
| blends | nb <= 2 | nb <= 2, or nb <= 3 when motion >= 0.5"/yr |
| bright-star halo | reject | reject, unless the source moves with the star (kept, marked possible_companion) |

Everything else is unchanged from version 3.

Held-out fields, never queried before this freeze, chosen by the test2/test3 rule (richest
unused grid fields with |b| > 30°, |ecliptic latitude| 9-29°, no overlap with dev or test-test6):

| role | RA (deg) | Dec (deg) | radius (deg) | Galactic b | ecliptic lat |
|---|---|---|---|---|---|
| test7 | 225.763 | +12.0 | 5.642 | +55.7 | +28.0 |
| test8 | 164.211 | -18.0 | 5.642 | +37.0 | -22.7 |
| test9 | 183.051 | -12.0 | 5.642 | +49.7 | -9.8 |

Each field is run once. What is reported, pooled over the three fields and per field:
recovery of known L/T/Y inside the limits (W2 8.0-15.5, motion >= 0.1"/yr) in bins of W2
brightness with 68% intervals; the overall fraction with its interval; false positives per deg²;
the unlisted leads; every miss with its reason. Richard noted the 80% figure is arbitrary, so
no single pass/fail number is set; the comparison of interest is v4 against the 72% (47/65)
that frozen v3 reached on its six held-out fields.

## Version 3 record (superseded)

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
config/fields.yaml sha256: fe743eb45d8c62f399581e5e1556c8f302043b9589bd0415ea0ecc3ffbbbba51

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
