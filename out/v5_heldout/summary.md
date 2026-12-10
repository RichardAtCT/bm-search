# Version 5 held-out test on h01-h12 (run once after the freeze)

Frozen 2026-12-10 at commit 49fa509 (prereg/thresholds.md, version 5), on Richard's approval.
Fields h01-h12: 12 x 100 deg² at 20 < |b| < 36, never queried before the freeze. v4 was
scored on the same data (same code with the three v5 selection settings off). Nothing was
changed after the freeze. Scripts: `tools/heldout_v5.py`, `tools/revet_survey_v5.py`,
`tools/triage_cold_leads.py out/v5_heldout`.

## Recovery of known L/T/Y inside the limits (W2 <= 15.5, motion >= 0.1"/yr)

| | v5 | v4 |
|---|---|---|
| all | **70/84 = 83%** (68%: 79-87%) | 69/84 = 82% (78-86%) |
| W2 < 13 | 6/9 | 6/9 |
| W2 13-14 | 16/17 | 16/17 |
| W2 14-15 | 30/38 | 29/38 |
| W2 15-15.5 | 18/20 | 18/20 |
| motion 0.5-1"/yr | 6/8 | 5/8 |
| L | 51/65 | 51/65 |
| T | 19/19 | 18/19 |
| cold channel: T/Y at W2 15.5-16.0 | 1/9 | 0/9 |
| unknown survivors per deg² | 1.75 | 1.55 |

Training (90 fields) predicted 84.6% for v5 and 81.7% for v4: the held-out numbers match.
The v5 gain is small here because these fields hold no movers above 1"/yr, where the
chain fix helped most in training. Objects v5 gains: Ross 19B (h02) and WISEPA J0500-1223 (h12).

## The 14 v5 misses inside the limits (`known.csv`)

| reason | n | objects |
|---|---|---|
| bright-star halo | 5 | J0028+3226 L8.5, J0757+7359 L2, J0530-3654 L4, J0532-3821 L4.5, J0749+4804 L4 |
| chain cut | 4 | 2MASSW J1155-3727 L2.3 (W2 10.8, 0.79"/yr), J0039+3433 L8, J1208-3141 L6.5, 2MASS J0443+0002 L0 |
| not in the pre-filtered download | 3 | HD 46588B L9 (companion, 0.61"/yr), J1233-3941, J2042-0111 |
| blend | 2 | J2048-0348 L3, J1802+4315 L2.5 |

All misses are L dwarfs. Halo and chain losses are higher than in training, as expected at
lower latitude (more stars, more neighbours). The chain cut still removes real bright movers
in crowded fields.

## Leads (`leads_v5vet.csv`, `cold_leads_triage.csv`)

1,396 lead objects after merging split rows. v5 vetting: 34 L/T candidates, 28 L/T with motion
unconfirmed, 87 L-like and 133 T-like without counterpart; the rest are side-detections (353),
M dwarfs (317), galaxies (268) or faint without counterpart (184).

One strong candidate (Gaia DR4 parallax S/N >= 5, M_G >= 16.9): **J044322.24-083802.0** (h12),
W2 13.48, W1-W2 0.28, motion 0.13"/yr, parallax 25.0 +/- 2.4 mas (about 40 pc), M_G 18.0.
Not in SIMBAD within 10". Colours point to the M/L boundary. A lead, not a discovery.

152 T-coloured leads triaged in Legacy Surveys DR10, NSC DR2 and VHS: 64 galaxy or quasar,
11 W2 not confirmed, 45 no deep coverage, 1 warm, 31 cold-looking (12 red J-W2, 12 z-dropout,
7 red optical). None has an NSC motion that agrees with CatWISE; where NSC has a motion it
disagrees (11), so many of the 31 may be spurious WISE sources at these latitudes.
