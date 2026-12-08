# bm-search

A proof of concept for finding nearby brown dwarfs from their motion and colour in public WISE data (CatWISE2020), cross-matched with Gaia DR3 and scored against known brown dwarfs. Read `SPEC.md` first: it is the source of truth for scope, success criteria and layout.

## How to work here

- **Python** for all science code: astropy, astroquery, pyvo, pandas, DuckDB/Parquet. Pin dependencies (`pyproject.toml` or `requirements.txt`).
- **One script per pipeline step** under `src/`, each reading from and writing to disk. Steps can be rerun safely. A `Makefile` (or equivalent) runs the lot with `make all`.
- **Cache archive queries** in `data/raw/` with the query text and a timestamp. Never re-query an archive if a cached result exists, unless asked. `data/` stays out of git.
- **Units:** CatWISE motions are arcsec/yr, Gaia's are mas/yr. Name variables with their units (`pm_arcsec_yr`, `pm_mas_yr`) and add a test for every conversion.
- **Epochs:** CatWISE positions are at MJD 57170 (2015.4) and Gaia DR3 at J2016.0. Every cross-match moves positions to a shared epoch first.
- **Check column names** against IRSA's CatWISE2020 column description page and the Gaia DR3 data model. Don't guess them.

## Rules that protect the result

- **Never look at test-field results or test-field reference lists while tuning.** Tuning happens on the development field only.
- **Freeze thresholds before the test run.** Write cuts, success numbers and field coordinates to `prereg/thresholds.md` and commit them before running the test field. After that, any change to cuts or code that affects the test run goes in `CHANGELOG.md` with the reason.
- **Unlisted candidates are leads, not discoveries.** Never describe one as a new brown dwarf in outputs or commit messages.
- **Report what was missed and why** (`out/misses.csv`), not just what was found.

## Order of work

1. Project skeleton, config for two fields, `Makefile`.
2. CatWISE and Gaia queries with caching (start with a tiny area to check columns and units).
3. Reference lists: load UltracoolSheet v2.1.0 and the Backyard Worlds L/T candidate table (Schneider et al. 2026, arXiv:2604.01323).
4. Cross-match, cuts and scoring on the development field.
5. Freeze thresholds in `prereg/`, then run the test field.
6. Checking the unknowns (SIMBAD, unWISE cutouts), then the report.
7. Stretch goal: catalogue-level fake-object tests.

Stop and ask Richard before choosing the two fields and before freezing thresholds.
