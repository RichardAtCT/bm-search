**Ultracool Dwarf Candidates near the M/L Boundary from a Preregistered CatWISE2020 Motion Search with Gaia DR4 Parallaxes**

[Author name], [Affiliation or "Independent researcher", City, Country], [email], ORCID [0000-0000-0000-0000]

**Abstract.** I describe a reproducible search for nearby ultracool dwarfs that selects CatWISE2020 sources by proper motion and W1−W2 colour and cross-matches them with Gaia. Selection thresholds were frozen in a written preregistration before each test. On twelve 100 deg² fields never queried before the freeze, the final version recovers 70 of 84 known L, T and Y dwarfs (83%; 68% interval 79–87%) with W2 ≤ 15.5 mag and μ ≥ 0.1″ yr⁻¹. An earlier frozen version recovers 721 of 895 (81%) over 80 further fields (≈8,000 deg²). Automatic vetting against 2MASS, Pan-STARRS and Gaia leaves 98 red, point-like movers. Nine have Gaia DR4 parallaxes with S/N ≥ 5, placing them at 40–95 pc with absolute magnitudes of late-M to early-L dwarfs. Six of those nine, and 53 of the 98, are in none of the lists I checked. All remain unconfirmed candidates.

**Method**

The pipeline queries CatWISE2020 (Marocco et al. 2021) in 100 deg² circular fields at |b| > 20°, keeping sources with W1−W2 ≥ 0.15 mag, 8 ≤ W2 ≤ 15.5 mag and proper-motion S/N ≥ 8. CatWISE motions (arcsec yr⁻¹, epoch MJD 57170) are propagated to the Gaia epoch before matching to Gaia DR3 and DR4. Sources are rejected inside bright-star halos, in chains of neighbouring detections, with artefact flags, or where a Gaia match gives M_G < 14.5 (a star). Survivors are ranked by reduced proper motion H_W2.

Thresholds were tuned only on training fields, then written to a preregistration file with configuration hashes and committed before each held-out run. Each version was scored once on fresh fields and never retuned on them. Recovery is measured against UltracoolSheet v2.1.0 (Best et al. 2025) and the Backyard Worlds L/T list of Schneider et al. (2026).

Unmatched survivors ("leads") pass an automatic vetting chain: a counterpart in 2MASS or Pan-STARRS that lies on the CatWISE motion track, has late-M or L colours (J−W2 ≳ 2, or i−z ≥ 1.4 without 2MASS), is point-like in Pan-STARRS, and is not a side-detection of a brighter neighbour. Code, preregistrations, the change log and the full candidate table are on Zenodo (doi:[to be assigned]).

**Completeness**

Five frozen versions scored 72–84% on their own held-out fields; the final version scored 83%. Final-version misses on the twelve held-out fields are all L dwarfs: bright-star halos (5), the chain cut (4), objects outside the pre-filtered download (3) and blends (2). Recovery is lower for W2 < 13 mag, where halos and blends dominate, and very low for faint, slow T dwarfs: only 1 of 9 T/Y dwarfs at W2 15.5–16 passes an exploratory cold channel. CatWISE motions alone do not reach them.

The vetting chain is the weaker step. Applied to 300 recovered known L/T dwarfs, it passes only 33% (8% for T5 and later), mainly because the J−W2 cut excludes early L dwarfs and because 2MASS positions are matched too tightly for fast movers. The candidate list is therefore incomplete as well as unconfirmed.

**Candidates**

The 98 vetted candidates (64 from the 80-field survey, 34 from the held-out fields) have median W2 = 14.7 mag, median μ = 0.13″ yr⁻¹ and W1−W2 = 0.16–0.53 mag except three with W1−W2 = 0.79–1.54 mag. Their colours place nearly all of them near the M/L boundary. Table 1 lists the nine with Gaia DR4 parallax S/N ≥ 5 and M_G ≥ 15.5 mag; one more with a parallax (M_G = 14.8) is probably an M dwarf.

I checked all 98 against SIMBAD, UltracoolSheet v2.1.0 (including entries in progress), Schneider et al. (2026) and MOCAdb (Gagné et al. 2026), within 10″. None is in SIMBAD, UltracoolSheet or Schneider et al. 45 are in MOCAdb: 21 typed M9–L3 from SPHEREx spectrophotometry by Gagné et al. (2026), 19 photometric candidates of Carnero Rosell et al. (2019) and 5 others. That independent agreement supports the selection. The other 53 were found in none of these lists. VizieR was unreachable at the time of writing, so a wider catalogue check is still needed.

Among the nine with parallaxes, J044322.24−083802.0 (25.0 ± 2.4 mas) and J143102.58+742901.5, J203936.95−562005.4 and J084315.59+464031.1 (≈48–51 pc) are the nearest. Their M_W2 of 10.3–10.7 mag suggests spectral types near L0–L2. Near-infrared spectra are needed to confirm types and rule out late-M dwarfs. I make no claim that any candidate is a brown dwarf.

**Table 1.** Candidates with Gaia DR4 parallaxes. Positions are CatWISE2020 (epoch 2015.4). "Listed" names a prior list; "–" means none found.

[Table 1 goes here: see the table section of this doc.]

**Acknowledgments.** This work uses CatWISE2020, Gaia, 2MASS, Pan-STARRS1, UltracoolSheet, MOCAdb and SIMBAD. Claude (Anthropic), an AI assistant, wrote and ran the analysis code under my direction and drafted this note; I checked the results, the text and every reference.

**References**

Best, W. M. J., et al. 2024, The UltracoolSheet v2.1.0, Zenodo, doi:10.5281/zenodo.15802304
Carnero Rosell, A., et al. 2019, MNRAS, 489, 5301
Gagné, J., et al. 2026, arXiv:2604.22012
Gaia Collaboration 2026, [Gaia DR4 reference, to confirm]
Marocco, F., et al. 2021, ApJS, 253, 8
Schneider, A. C., et al. 2026, arXiv:2604.01323
