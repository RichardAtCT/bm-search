# bm-search

Proof of concept: find nearby L, T and Y dwarfs from their motion and colour in
CatWISE2020, cross-matched with Gaia DR3, and scored against known brown dwarfs
(UltracoolSheet v2.1.0 and the Backyard Worlds L/T candidates of Schneider et al. 2026).
`SPEC.md` is the source of truth for scope and success criteria.

**Status (2026-12-11):** run on real data. Frozen v5 cuts recover 70 of 84 known L/T dwarfs on
12 held-out fields; the earlier v4 cuts recover 721 of 895 over 80 fields. The vetted leads are
ultracool dwarf candidates, mostly near the M/L boundary. None is a confirmed brown dwarf.
See `CHANGELOG.md`, `prereg/` and `paper/rnaas/` for the frozen thresholds, results and candidate table.
Analysis code was written and run with Claude (Anthropic), an AI coding assistant, under the author's direction.

## Run it

```
make venv                 # Python 3.11+; installs pinned requirements.txt
make test                 # unit tests (units, epochs, cuts, scoring, leakage guard)
make demo                 # whole pipeline offline on a synthetic field -> demo/out/dev/
make propose-fields       # count known L/T/Y in candidate fields -> out/fields/
make all FIELD=dev        # real run on the development field (needs archive access)
make inject FIELD=dev     # stretch goal: catalogue-level fake-object completeness
```

The test field refuses to run until `prereg/thresholds.md` contains `STATUS: FROZEN`
and is committed (`src/common.py: guard_test_field`).

### Manual step: Backyard Worlds table

Schneider et al. (2026) publish their table only as the AJ machine-readable table.
Download it from the article page and save it as `data/external/schneider2026_table1.txt`
(CDS/MRT format; a CSV with the same column names also works). Without it, scoring
uses UltracoolSheet only and says so.

## Pipeline

| step | script | output |
|---|---|---|
| 1 fields | `src/propose_fields.py`, `config/fields.yaml` | `out/fields/field_proposals.csv` |
| 2 CatWISE query (pre-filter, tiled, cached) | `src/query_catwise.py` | `data/derived/<field>/catwise.parquet` |
| 3 Gaia DR3 cross-match at J2016.0 | `src/crossmatch_gaia.py` | `xmatch.parquet` |
| 4–5 cuts + H_W2 ranking | `src/select_candidates.py` | `cuts.parquet`, `survivors.parquet` |
| 6 reference lists + scoring | `src/truth.py` | `out/<field>/candidates.csv`, `misses.csv` |
| 7 SIMBAD + unWISE cutouts + notes | `src/vet.py` | `out/<field>/vet_notes.csv`, `cutouts/` |
| 8 report | `src/report.py` | `metrics.json`, `report.md`, plots |
| stretch | `src/inject.py` | `completeness.csv/png` |

Cuts and settings live in `config/pipeline.yaml`. Archive results are cached in
`data/raw/<kind>/` as Parquet plus a JSON file holding the exact query and a UTC
timestamp; a cached query is never re-run (delete the file to force it).

Units: CatWISE motions are arcsec/yr, Gaia's mas/yr; columns carry their unit
(`pm_arcsec_yr`, `gaia_pmra_mas_yr`) and conversions are tested.
Epochs: CatWISE `ra_pm/dec_pm` are at MJD 57170 (J2015.40) and are moved to J2016.0
before matching Gaia; reference-list positions are moved to the CatWISE epoch before scoring.

Unlisted candidates are leads, not discoveries.

## Results

None yet on real data. See `CHANGELOG.md` for decisions and open questions.

## Licence

Code: MIT (see `LICENSE`). Archive data belong to their providers (IRSA/CatWISE2020, ESA Gaia, 2MASS, Pan-STARRS1) and are not redistributed beyond derived tables.

## SPHEREx typing of the candidates

`src/spherex/` pulls SPHEREx DR1 + QR3 cutouts, extracts spectra and types them. Results: `out/spherex/summary.md`.
Run in order: `build_sample.py`, `neighbours.py`, `astrometry.py`, `fetch.py` (about 50 min), an ePSF fetch (`fetch_epsf.py`),
`photometry.py`, `templates.py`, `type_targets.py`, `companion_fakes.py`, `report.py`.
Needs the SPIFF templates (Zenodo 19051216, `spiff_templates_hybrid_csv.zip`) and `spherex_bins.csv` from the SPIFF repository
in `data/raw/spherex/spiff/`, and the UltracoolSheet v2.1.0 main CSV in `data/raw/spherex/`.
