# Version 5: FROZEN 2026-12-10 (see prereg/thresholds.md)

Written 2026-12-10 from the independent audit (Claude Doc "Brown dwarf search: independent audit").
Nothing here has touched the proposed held-out fields: they have never been queried.

## Training data

All 90 earlier fields are spent and are v5 training data (`config/fields_v5.yaml`, role dev):
dev, test, test2-test9, s01-s80. 9,000 deg², 1,054 known L/T/Y inside the v4 limits.
Selection changes were scored with `src/eval_v5.py` (`out/training/eval_v5.csv`).

## Selection changes (config/pipeline.yaml)

| change | why (audit finding) | training effect (90 fields) |
|---|---|---|
| Chain cut counts objects, not rows: survivor rows within 15" are one object (`split_merge_arcsec: 15`). All rows are kept; extra rows are flagged `split_secondary` | 1: CatWISE splits fast movers into up to 6 rows over up to 15"; the chain cut deleted them all | 861 -> 878 recovered; > 1"/yr 12/29 -> 22/29 |
| Inside a bright-star halo, keep a mover >= 0.5"/yr at motion S/N >= 20 whose motion differs from the star's Gaia motion by >= 0.2"/yr | 8: halos were the largest single loss (eps Indi B, 2MASS J1506+1321) | 878 -> 886; > 1"/yr 22/29 -> 27/29; unknowns 1.70 -> 1.76 per deg² |
| Cold channel: W1-W2 >= 1.2 (or no W1) may go to W2 16.0 at W2 S/N >= 7 | 3: the limits exclude most T dwarfs | 886 -> 892 inside limits; 12/198 known T at W2 15.5-16.5 (was 0); unknowns 1.84 per deg² |

Result on training: 892/1,054 = 84.6% inside the limits (v4 on the same data: 861 = 81.7%).
The halo and cold-channel settings were picked from small grids on these 90 fields, so the
training figure is optimistic. A first chain fix that dropped extra rows was rejected because
it removed a real T7.5 companion 9" from its L-dwarf primary (ULAS J1416+1348).

The cold channel barely reaches the faint T dwarfs: CatWISE motions at W2 ~16 rarely reach
S/N 8. Fitting unTimely motions for every colour-selected source (audit suggestion) was
tried before the freeze and did not help (section below), so it is not in v5.

## Vetting changes (post-selection; never feed back into the cuts)

`tools/vet_v5.py` replaces `tools/vet_survey_leads.py`; `tools/triage_cold_leads.py` is new.
- 2MASS and Pan-STARRS matched at the position the CatWISE motion predicts for each survey
  epoch; galaxy rule scaled with i magnitude; colour judged with W1-W2 and J-W2 together;
  sources with W1-W2 >= 0.4 kept even without a 2MASS/PS1 counterpart.
  On 400 recovered known dwarfs from the training fields: kept 74% (L0-L4), 82% (L5-L9),
  93% (T0-T4), 100% (T5+); v4 rules kept 33% overall and 8% of T5+. On 400 v4 "not red"
  leads (mostly M dwarfs): kept 16%. `out/training/vet_v5_calibration.csv`.
- Strong = L/T candidate whose Gaia DR4 parallax (S/N >= 5) gives M_G >= 16.9 (L0 or later).
- T-coloured leads (W1-W2 >= 0.8) checked in Legacy Surveys DR10, NSC DR2 and VHS DR5:
  r - z >= 2.5 (or no r) with z - W2 >= 4.4 = cold; LS source whose forced W2 disagrees = WISE
  source not confirmed. On 116 recovered known T/Y: 90% kept as cold.
  `out/training/cold_triage_known.csv`.

## Held-out test (Richard approved 2026-12-10: "Freeze v5 and run h01-h12")

Fields h01-h12 in `config/fields_v5.yaml`: 100 deg² each at 20 < |b| < 36 (whole circle at
|b| >= 20), no overlap with any spent field, >= 15 deg from the Magellanic Clouds, picked in a
fixed random order (seed 5, `tools/propose_v5_fields.py`), not richest-first. 84 known L/T/Y
inside the v4 limits (counted, not looked at). Lower latitude means more stars and more
crowding, so a lower recovery than on training is expected; that is part of what this tests.

Procedure, per field: `query_catwise.py`, `crossmatch_gaia.py`, `untimely_pm.py` (main mode),
`select_candidates.py`, `truth.py`, `vet.py`; then `tools/revet_survey_v5.py` (v5 vetting of the
leads), `tools/heldout_v5.py` (pooled v5 and v4 scoring) and `tools/triage_cold_leads.py
out/v5_heldout`. All run with `BM_FIELDS=config/fields_v5.yaml`.

Run once, after the freeze: v5, and v4 (the same code with the three new selection settings off,
which reproduces the v4 cuts), on h01-h12, so the
two versions are compared on the same fresh sky.

Reported (no pass/fail number; Richard 2026-12-09: the 80% target was arbitrary):
- recovery of known L/T/Y inside the limits, with a 68% interval, by W2, by motion and by type,
  for v5 and v4; recovery of known T at W2 15.5-16.0 by the cold channel;
- unknowns per deg², and the v5 vetting verdicts and cold triage on the new leads;
- the vetting pass rate on the recovered known dwarfs of the held-out fields;
- every miss with its reason.

## Tried and not adopted: unTimely motions for every red source (2026-12-10)

Richard asked to try this before the freeze. 139 of the 198 faint known T dwarfs
(W2 15.5-16.5, motion >= 0.1"/yr) never reach the cuts, because the CatWISE query keeps
only motion S/N >= 3. So a second CatWISE query took every red source (W1-W2 >= 0.8 or no
W1, W2 <= 16.5) with no motion condition (`query_catwise.py --red`, about 60,000 per
field), matched them to Gaia, and fitted a motion to their unTimely W2 epochs
(`untimely_pm.py --red`).

Checked on the three training fields with the most faint known T dwarfs (test, s13,
s45: 20 such dwarfs, 175,000 red sources; `tools/check_untimely_red.py`,
`out/training/untimely_red_check.csv`):

| motion S/N at least | known faint T passing, unTimely motion | same, CatWISE motion | cold red sources (W2 15.5-16.5) passing, unTimely |
|---|---|---|---|
| 3 | 9/20 | 9/20 | 423 of 21,069 |
| 4 | 3/20 | 7/20 | 74 |
| 5 | 3/20 | 6/20 | 28 |

At W2 around 16 the single-epoch unTimely positions are too noisy: the unTimely motion
is no more precise than CatWISE's (which is fitted to the same WISE images). It would
not raise faint-T recovery at any false-positive rate worth having, so the full 90-field
run was stopped and **the v5 cuts are unchanged** (`cuts.use_red_query` stays false).
The code stays in the repository, switched off. Reaching faint slow T dwarfs needs
astrometry from outside WISE (Legacy Surveys, VHS/UKIDSS, NSC, Euclid), which v5 uses
only at the vetting stage (cold triage).

## Not done in v5 (from the audit's list)

Transplant test of position-dependent losses; unTimely as the primary motion (tested
for red sources, see above, and not adopted); SPHEREx spectra;
Euclid; the companion search around nearby Gaia stars; wider novelty lists (VizieR was down);
moving data/raw to durable storage. These remain next steps.
