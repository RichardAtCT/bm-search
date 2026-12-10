# Ultracool dwarf candidates from a preregistered CatWISE2020 motion search (bm-search)

Draft Zenodo package, 2026-12-10. Not yet uploaded. Accompanies the RNAAS note draft
(`rnaas_note_draft.md`). Fill in the author details in `.zenodo.json` before upload.

**These are unconfirmed candidates.** Their colours put almost all of them near the M/L
boundary (late-M to early-L). None has a spectrum from this work. Do not cite any of them
as a new brown dwarf.

## Files

| file | what it is |
|---|---|
| `candidates.csv` | 98 vetted candidates: 64 from the v4 survey (80 fields, s01-s80) and 34 from the v5 held-out run (12 fields, h01-h12), with photometry, Gaia DR4 parallaxes and the novelty check |
| `rnaas_note_draft.md` | text of the note as drafted |
| `method_summary.md` | how the pipeline works, how it was tested, and its known limits |
| `bm-search-code-acf8b1c.tar.gz` | snapshot of the code, configs, preregistrations, changelog and pooled outputs at commit acf8b1c (no raw archive data) |
| `scripts/novelty.py`, `scripts/moca_refs.py` | the novelty check used for `candidates.csv` (SIMBAD, UltracoolSheet, Schneider+2026, MOCAdb, VizieR) |
| `.zenodo.json` | upload metadata (draft) |

## `candidates.csv` columns

| column | unit | meaning |
|---|---|---|
| designation | | CatWISE2020 name (CWISE Jhhmmss.ss±ddmmss.s) |
| sample | | `v4_survey` or `v5_heldout` |
| field | | field id (100 deg² circle) |
| ra_deg_ep2015p4, dec_deg_ep2015p4 | deg | CatWISE2020 motion-fit position, epoch MJD 57170 (2015.4) |
| w2_mag, w1_minus_w2_mag | Vega mag | CatWISE2020 photometry |
| pm_total_arcsec_yr | arcsec/yr | CatWISE2020 total proper motion |
| j_minus_w2_mag, j_minus_k_mag | Vega mag | 2MASS J, Ks minus W2 / Ks (blank: no 2MASS counterpart on the motion track) |
| ps1_i_minus_z_mag | AB mag | Pan-STARRS1 PSF i−z |
| gaia_g_mag | mag | Gaia G of the matched source |
| gaia_dr4_plx_mas, gaia_dr4_plx_err_mas | mas | Gaia DR4 parallax and error |
| dist_pc, abs_g_mag, abs_w2_mag | pc, mag | 1/parallax and absolute magnitudes, only where parallax S/N ≥ 5 |
| in_table1 | bool | parallax S/N ≥ 5 and M_G ≥ 15.5 (Table 1 of the note) |
| pipeline_verdict | | `strong candidate` (Gaia parallax or motion support) or `candidate` |
| simbad_match_10arcsec | | SIMBAD objects within 10″ (CfA mirror, 2026-12-10); blank = none |
| ucs_or_byw_match_10arcsec | | UltracoolSheet v2.1.0 (10″) or Schneider et al. 2026 Table 1 (3″) match; blank = none |
| mocadb_name, mocadb_spt, mocadb_spt_ref, mocadb_refs | | MOCAdb match within 10″, its adopted spectral type (QUAL grade as given by MOCAdb) and references |
| prior_listing | | summary: `Gagne+2026 SPHEREx`, `Carnero Rosell+2019 photometric`, `Dal Ponte+2023 DES Y6 photometric`, `Theissen+2017 LaTE-MoVeRS`, `Brooks+2024`, `Karpov+2025`, `in MOCAdb, other` or `none found` |
| vizier13_label_v4 | | earlier check of v4 candidates against 13 VizieR brown dwarf tables (v4 sample only) |
| vizier_matches | | matches in 183 VizieR ultracool-dwarf catalogues (CfA mirror, 2026-12-10, 10″ + 15 yr of motion), with separation and photometric type where given |
| note | | flags, e.g. T-like colour or likely blend |

`prior_listing = none found` means "not in the lists above", not "new".
