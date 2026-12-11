# Wide-companion candidates: checks and shortlist (2026-12-11)

The 286 strong candidate companions from the whole-sky search (`summary.md`) were checked further,
in three steps.

1. **Novelty.** Each candidate was matched against MOCAdb (2"-10"), SIMBAD and 178 VizieR catalogues:
   ultracool lists, El-Badry+2021, WDS and Kervella+2022. A catalogue row only counts when it is
   closer to the candidate than to the host. 112 candidates are already listed as co-moving
   companions in Kervella+2022 (table A3), but as companions, not as ultracool dwarfs. 13 more
   are in ultracool lists (mostly Majaess+2026 and Reylé 2018), and SIMBAD or MOCAdb list others.
   **161 are in none of these.**
2. **Optical counterpart.** Legacy Surveys DR10 Tractor gives the nearest source within 2". For 73
   of the 161, that source is a galaxy or too blue (r-z < 1.5) to be an M8+ dwarf. For 13 the
   colours fit. 68 have no optical source, 32 of them because there is no coverage.
3. **By eye.** I looked at Legacy Surveys and unWISE cutouts, then pulled 2MASS, VHS and PS1
   photometry for the survivors.

**Main lesson.** Most CatWISE (channel A) candidates under 30" sit in the glare of a bright host.
CatWISE detections in a host's wings share its motion. The shifted-host control cannot measure
this, because the control has no star at the host position. The Gaia DR4 pairs (channel B) are
the reliable channel: each one is a separate resolved source with its own parallax and motion.

## Shortlist (`shortlist.csv`, cutouts in `shortlist-cutouts/`)

Distances are the host's Gaia DR4 parallax distance. Types are photometric estimates from M_G or
M_J at that distance. **All are candidate companions, not confirmed.**

**Tier 1: best cases**

| Candidate | Host | d (pc) | sep | Est. type |
|---|---|---|---|---|
| Gaia DR4 3758803305552601088 | LP 671-61 | 25 | 4.8" (121 au) | ~L4 (M_G 18.8) |
| CWISE J233017.69-083849.0 | SCR J2330-0838A (M4.25) | 47 | 14.7" (684 au) | late L (M_J 13.8, J-K 1.91) |
| Gaia DR4 828682333108939008 | Gaia DR3 828682333108901760 | 47 | 4.0" (189 au) | ~L2 (M_G 17.5, PS1 z-y 1.03) |
| CWISE J195727.62-763903.2 | Gaia DR3 6366043205223754624 | 72 | 14.9" (1,068 au) | L4-L5 (M_J 13.0) |

**Tier 2: Gaia DR4 pairs, M8 to L1 by colour (many will be stars at the bottom of the main sequence)**
1650434611912005632 (71 pc, M9), 1045107934168312192 (74 pc, L0-L1, host LSPM J1007+5617),
7115661298680064 (85 pc, M9-L0), 299700966784391552 (87 pc, M9), 6541642840039252992 (92 pc, M8),
4753443514271469568 (93 pc, M9-L0, host CD-46 810), 1144720762773183744 (95 pc, M8-M9).

**Tier 3: CatWISE only, not verified.** CWISE J204027.30+695924.1 (11" from the known sdL0
2MASS J2040+6959, no optical/NIR data), CWISE J095132.50-771156.3 (J-K 0.93, probably late M),
CWISE J070723.30-731702.4 (no NIR).

**Dropped:** CWISE J100625.67-144506.4. Its VHS counterpart is far too faint for its CatWISE W2,
so the WISE flux is host glare.

## Notes and what's next

- SCR J2330-0838 is named "A" in SIMBAD. A B component may already be in the literature; I found
  no SIMBAD entry for one.
- The two closest Tier 1 Gaia pairs (4-5" from the host) are blended in 2MASS and VHS. They need
  deeper or sharper near-infrared imaging, or the Gaia DR4 epoch photometry and spectra.
- SPHEREx spectra were not checked. The IRSA SPHEREx spectrophotometry tool is the next step for Tier 1.
- Spectroscopy would confirm the types. The four Tier 1 objects are bright enough (J ~15-17)
  for a 4-m class near-infrared spectrograph.
