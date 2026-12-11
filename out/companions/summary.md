# Wide ultracool companion search: whole-sky result (2026-12-11)

Branch `claude/project-thread-0tylu5` of bm-search, code in `src/companions/`. Cuts frozen in
`prereg/companions.md` (commit cd76e3a, Richard's approval) before the held-out half was scored.

## What ran

- Hosts: every Gaia DR4 star with parallax > 10 mas at S/N > 10 (1,567,387 stars, 768 HEALPix pixels).
- Channel A: IRSA upload join of every host moving >= 100 mas/yr against CatWISE2020 within
  10,000 au (cap 1,200"), with motion matched to the host. Channel B: Gaia DR4 sources around every
  host moving >= 50 mas/yr with matching motion and parallax.
- Shifted-host control: the same join with every host moved 1 deg, to measure chance pairs.

## Completeness (held-out half, scored once)

**55 of 74 known companions found (74%, 68% interval 68-80%).** That counts companions in scope:
separation 5"-300" and <= 10,000 au, M8 or later, host moving >= 100 mas/yr. The tuning half was 42/66 (64%).

| | found |
|---|---|
| 5-30" / 30-60" / 60-120" / 120-300" | 27/34, 9/17, 9/11, 10/12 |
| W2 < 13 / 13-14 / 14-15 / 15-16.5 | 13/17, 19/22, 10/10, 7/12 |
| M8-M9 / L / T-Y | 9/11, 39/49, 7/14 |

CatWISE found 47 and Gaia DR4 found 27; some companions were found by both. Of the 19 held-out misses
(`misses.csv`), 9 are not in CatWISE at all, usually because they sit in the halo of a bright host
(HD 3651B, HN Peg B, HD 203030B). Four failed the motion S/N cut (faint T dwarfs such as GU Psc b),
four sit in the Galactic plane, which is cut, and two have CatWISE motions outside the join tolerance.

## Chance pairs

Channel A: 767 control pairs vs 1,509 real ones. By separation, about 86% of pairs are real at 3-30",
52% at 30-60", 51% at 60-120" and 30% at 120-300". In channel B, no control pairs pass under 30"
(202 real pairs pass there).

## Candidates

2,190 passing pairs are not in the truth list. Vetting (`src/companions/vet.py`, after the freeze;
it does not change the score) keeps 286 **strong candidate companions**. These are close pairs in
high-purity bins with clean hosts and no background SIMBAD match. The same vetting keeps 54 of
130 known pairs, so the strong list is deliberately narrow.
Of the 286, 18 have a SIMBAD name ending in a component letter and 7 are already called ultracool
in SIMBAD. The other **261 are not listed as ultracool in SIMBAD**. By colour and absolute
magnitude at the host's distance, 135 look like M8-L0, 113 like L, and 13 are red (W1-W2 >= 0.9).
Purity from the control suggests about 235 of the 261 are real co-moving pairs.

Nearest unlisted strong candidates (`candidates.csv`): Gaia DR4 3758803305552601088 (4.8" from
its host, 25 pc, M_G 18.8, likely L); CWISE J064539.35-425002.0 (26 pc, 9"); CWISE
J201248.53-313029.9 (27 pc, W1-W2 0.84, M_W2 12.4, possibly late L). Red candidates with M_W2 >= 11.5
that could be T dwarfs: CWISE J113009.26+362414.9 (36 pc), J194959.13-673155.7 (44 pc),
J180607.11+481938.1 (45 pc), J025410.87+265116.8 (51 pc).

All are **candidate companions, not discoveries**. They have not been checked by eye in images (no
cutouts were made). They have not been checked against MOCAdb, VizieR or El-Badry et al. 2021
(VizieR was down earlier). Many "M8-L0" candidates will be late-M stars, not brown dwarfs.

## Files

`pairs.csv` (every passing pair, with status and vetting flags), `candidates.csv` (286 strong),
`misses.csv`, `completeness.png`, `chance_rates.csv`, `truth_pairs.csv`, `score_*.csv`.
