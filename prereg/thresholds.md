# Pre-registered thresholds — DRAFT, NOT FROZEN

This file is a draft. The pipeline refuses to run the test field (or any field that
overlaps it) until all of these hold (`src/common.py: prereg_is_frozen`):

1. a line reading exactly `STATUS` + `: FROZEN` (written here split so this draft doesn't count);
2. one line per frozen config file, `config/pipeline.yaml sha256: <hex>` and
   `config/fields.yaml sha256: <hex>`, matching the files (`make freeze-hashes` prints them);
3. `config/`, `src/` and `prereg/` have no uncommitted changes.

Richard approves the fields and the numbers before the freeze line is added.

## Fields (to be chosen by Richard)

| role | RA (deg) | Dec (deg) | radius (deg) | area (deg²) |
|---|---|---|---|---|
| dev  | TBD | TBD | 5.642 | 100 |
| test | TBD | TBD | 5.642 | 100 |

## Cuts (from config/pipeline.yaml after dev-field tuning)

| cut | value |
|---|---|
| total motion | ≥ TBD ″/yr (start 0.1) |
| motion S/N (with 0.02″/yr per-component floor) | ≥ TBD (start 5) |
| W1−W2 | ≥ TBD (start 0.4) |
| W2 limit | ≤ TBD (start 16.5) |
| W2 S/N | ≥ TBD (start 10) |
| ab_flags / cc_flags | "00" / "0000" |
| nb / na | ≤ 1 / 0 |
| Gaia star rejection | plx S/N ≥ 5 and M_G < 13.0, or G−RP < 1.0 (motion-consistent matches only) |

## Success numbers

- Recovery of known L/T/Y dwarfs inside the stated limits (W2 ≤ limit, motion ≥ cut): ≥ 80%.
- False positives per deg²: measured and reported, each labelled.

## Code version

Git hash of the frozen commit: TBD
