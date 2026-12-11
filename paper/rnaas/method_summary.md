# Method summary

**Goal.** Find nearby ultracool dwarfs from motion and colour in public WISE data, and
measure honestly how many known ones the method recovers.

**Data.** CatWISE2020 (IRSA), Gaia DR3 and DR4 (ESA archive), 2MASS, Pan-STARRS1;
reference lists UltracoolSheet v2.1.0 and Schneider et al. (2026, Backyard Worlds L/T).

**Selection (frozen v5).** 100 deg² fields at |b| > 20°. CatWISE sources with W1−W2 ≥ 0.15,
8 ≤ W2 ≤ 15.5, motion S/N ≥ 8 (with a 0.02″/yr per-axis systematic floor). CatWISE
positions (epoch 2015.4) are moved to the Gaia epoch before matching. Rejected: bright-star
halos (fast movers exempt), chains of neighbouring detections (split rows of one object
merged first), artefact flags, blends, Gaia matches that are ordinary stars (M_G < 14.5).
Ranked by reduced proper motion H_W2. An exploratory cold channel takes W1−W2 ≥ 1.2 to W2 16.

**Testing.** Thresholds were tuned only on training fields, then frozen in
`prereg/thresholds.md` (with config hashes) and committed before each held-out run. Each
version ran once on fresh fields:

| version | held-out fields | recovered |
|---|---|---|
| v1 | test | 9/12 (75%) |
| v2 | test2 | 14/19 (74%) |
| v3 | test3-test6 | 47/65 (72%) |
| v4 | test7-test9 | 38/45 (84%) |
| v4 survey | s01-s80 (≈8,000 deg²) | 721/895 (81%) |
| v5 | h01-h12 (20° < \|b\| < 36°) | 70/84 (83%; 68% interval 79-87%) |

Recovery counts known L/T/Y with W2 ≤ 15.5 and μ ≥ 0.1″/yr.

**Vetting.** Leads (unmatched survivors) are checked for a counterpart on the CatWISE motion
track in 2MASS or Pan-STARRS with late-M/L colours (J−W2 ≳ 2, or i−z ≥ 1.4 without 2MASS),
point-like PS1 morphology, and no brighter neighbour. "Strong" adds Gaia DR4 parallax S/N ≥ 5
or agreeing Gaia motion.

**Known limits.**
- v5 misses on h01-h12 are all L dwarfs: halos 5, chain cut 4, pre-filter 3, blends 2.
- Faint, slow T dwarfs are largely out of reach: 1/9 T/Y at W2 15.5-16 recovered.
- The vetting chain passes only 33% of recovered known L/T dwarfs (8% for T5+), so the
  candidate list is incomplete. The J−W2 ≥ 2 cut excludes many L0-L1; 2MASS matching is too
  tight for movers above ~0.6″/yr.
- Candidates have W1−W2 < 0.53 except three; they are late-M/early-L objects.
- Fake-object tests do not exercise the position-dependent cuts (halo, chain, blend, flags).
- Per-tile CatWISE motion systematics (up to ~40 mas/yr) are not corrected.

**AI use.** Claude (Anthropic) wrote and ran the pipeline code and drafted the text under
the author's direction; the author reviewed the results.
