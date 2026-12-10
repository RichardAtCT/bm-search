# v4 survey run: frozen v4, unchanged, over up to 80 fresh fields

Written 2026-12-09 before any query of these fields.

- Code and cuts: frozen v4 (prereg/thresholds.md, commit e9f6a73). No cut, threshold or code
  path that affects selection changes for this run. config/pipeline.yaml and config/fields.yaml
  keep their frozen hashes.
- Fields: config/fields_survey.yaml, s01-s80, chosen by the rule written at its top
  (greedy richest-first, |b|>30 throughout, no overlap with any earlier field). Run in that order
  as far as compute allows; every field started is reported, none dropped.
- Reported per field and pooled: known L/T/Y recovered / known inside limits, recovery against W2,
  unknowns per deg2, leads, and every miss with its reason.
- Leads go through the post-selection vetting chain (published lists, SIMBAD, 2MASS side-detection
  and J-W2, Pan-STARRS shape and colour, multi-survey motion, Gaia DR4 parallax). Vetting never
  feeds back into the cuts. Unlisted candidates are leads, not discoveries.
