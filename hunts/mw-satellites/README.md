# Milky Way satellite search in Legacy Surveys DR11 south + Gaia DR4

Response to the Skydex hunt `milky-way-satellites`. Richard Atkinson (independent researcher), analysis run with
Claude (Anthropic) as a coding and analysis assistant. Rules were written before candidates were inspected:
[`prereg/search_rules.md`](prereg/search_rules.md) (with two dated amendments).

## Result in one paragraph

A matched-filter isochrone search of 21,700 deg² of Legacy Surveys DR11 south (DECam, |b| > 15°) followed by a
Gaia DR4 proper-motion coherence test of **every** one of the 5,901 uncatalogued ≥5.5σ imaging peaks finds **no new
Milky Way satellite beyond what the false-pass controls predict**. 265 peaks pass the Gaia test; 131 are explained
by catalogued structures (extragalactic globular-cluster systems, galaxy clusters, streams, Sagittarius,
anticentre disc structure, Magellanic periphery, Galactic globular-cluster debris). At |b| > 30° 54 of 1,123 peaks pass, 41 are
explained, and the 13 left match the 13.5 false passes expected from field controls (1.2%). At |b| < 30° the pass
rate (4.4%) is no higher than the field-control rate (4/58 = 7%). The 31 unexplained compact passes are listed as
leads only; 17 lie on dusty sight lines toward the bulge/Ophiuchus. An independent DR11 test of the other Skydex
candidate in this hunt, Skydex-Pup1 (118.180, −48.068), finds its bright co-moving stars have no faint main sequence.

## Numbers

| Stage | Result |
|---|---|
| Area | 21,700 deg² (6,472 nside-32 pixels, psfdepth g ≥ 24.0, r ≥ 23.5), 1,155 DR11 sweeps |
| Imaging peaks | 118,264 merged objects; 1,799 known; 5,901 unknown at ≥ 5.5σ |
| Known systems in footprint, imaging | 47 / 81 at ≥ 5.5σ (dwarfs 27/55, new GCs 8/9, ambiguous 12/17) |
| Known systems, Gaia test | 27 / 62 pass (Wechsler 2026: 59/96) |
| Field controls (4.5–5σ peaks), Gaia test | 7 / 300 pass: 3/242 at |b|>30°, 4/58 at |b|<30° |
| Candidates, Gaia test | 265 / 5,901 pass |
| Vetting | 131 explained, 103 wide (12′) unexplained, 31 compact unexplained |

Imaging completeness from 1,600 injected old metal-poor satellites (r_h < 100 pc, fraction at ≥ 5.5σ):

| distance | M_V −5 | −4 | −3 | −2 | −1 |
|---|---|---|---|---|---|
| 20–50 kpc | 1.00 | 1.00 | 1.00 | 0.79 | 0.56 |
| 50–126 kpc | 1.00 | 0.94 | 0.77 | 0.45 | 0.15 |
| 126–316 kpc | 0.92 | 0.43 | 0.03 | 0 | 0 |

The Gaia stage passes about half of known systems brighter than M_V = −3 and fewer fainter ones (needs ≥ 4
co-moving Gaia stars), so the end-to-end completeness is lower than the imaging table.

## Data bug worth knowing (amendment 2)
TAP services truncate silently: ESA's synchronous Gaia endpoint returned exactly 50,000 rows and GAVO's
`gaia.dr4lite` defaults to MAXREC = 20,000. 767 candidate tests had used truncated cones and were re-run.
Pass `MAXREC` explicitly and treat a result that reaches it as a failure.

## Files (`results/`)
- `peaks_gaia_test.csv`: all 5,901 peaks with distance modulus, aperture, significance and Gaia p-values.
- `gaia_passes_vetted.csv`: the 265 passes with vetting columns and tier.
- `known_systems_recovery.csv`, `field_controls_gaia_test.csv`, `injections.csv`.
- `figure.png`, `completeness.png`, `pup1_check.png`.

## Prior art
Wechsler (2026, arXiv:2612.17300) ran a DR11 matched filter and a Gaia DR4 test of 160 candidates. This search
tests every peak, publishes every p-value, and adds field controls and injections.

## Review note (2026-12-20): comparison apertures past the Gaia cone edge
Comparison apertures were drawn with centres out to 0.75° and radii up to 12′, so many reached past the
0.8° Gaia cone and were partly empty. That biases p-values low for the 6′ and 12′ apertures. A null
simulation (`src/test_aperture_edge.py`, uniform field, 400 trials) gives, for 12′ apertures, mean p_sel
0.43 before and 0.53 after the fix and P(p_sel ≤ 0.05) 0.070 → 0.062; 3′ apertures are unaffected.
`aperture_test(..., data_radius_deg=0.8)` now keeps every comparison aperture inside the cone, and
`pmstage.py` passes it. The published numbers were not re-run (the reduced sweeps are no longer on disk).
Field controls were run with the same code, so the null-versus-control comparison is not biased by this;
the absolute pass counts for 12′ apertures (103 wide passes) are probably slightly high.
