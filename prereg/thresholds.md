# Pre-registered thresholds

STATUS: FROZEN

Frozen on 2026-12-09 at 04:51 UTC, on Richard's approval in the project thread ("Let's do it!"),
after dev-field tuning only. The test field had not been queried or looked at, and neither
had its reference-list contents, beyond the counts from `make propose-fields` used to choose
the fields. Any later change to cuts or code that affects the test run goes in `CHANGELOG.md`
with the reason.

config/pipeline.yaml sha256: c6e5ddd6c86b0fdfc33b50ab3210c56b775f066ce93ca136117fbe570fb5cd39
config/fields.yaml sha256: 83ce3736909a103914a50bfa660783d7b40b472f4a760f73ab9eb70185fa9302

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
| ab_flags / cc_flags | all zeros (blank cc_flags = no AllWISE counterpart = clean) |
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

The frozen commit is the one that adds this file; its git hash is written into
`out/test/metrics.json` and the report by `report.py`.
