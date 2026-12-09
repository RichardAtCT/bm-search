# Checks on the 319 v4 leads (test7-test9)

**Novelty** (`tools/novelty_check.py`): each lead matched against 13 published brown dwarf
compilations and candidate lists on VizieR (Kirkpatrick 2019/2021/2024 20 pc censuses,
Best 2020/2021, Meisner 2020 CatWISE/Backyard Worlds candidates, Rothermich 2024 companions,
Karpov 2025 unTimely movers, Skrzypek 2016, Carnero Rosell 2019 DES, Reyle 2018 Gaia).
Leads already had no match in SIMBAD, UltracoolSheet or the Backyard Worlds table.
Result: 318 apparently new, 1 listed candidate (a W2 9.0, 2.3"/yr star in Kirkpatrick+2024).
The same matcher finds 20 of the 72 known objects in these fields, so it works; the lists
just cover a small part of the sky's brown dwarfs. Not checked: the SPHEREx ultracool
library (Gagne+2026), not on VizieR yet.

"Apparently new" only means "not in these lists". Most leads are faint, have early-L or
M-like colours (W1-W2 0.2-0.4) and small motions; many will be galaxies, noise or
ordinary stars. They are leads, not discoveries.

**Motion** (`tools/v5_check_leads.py`, shift-and-stack of single WISE exposures, 2010-2024):
46 leads move fast enough to test (>= 0.3"/yr).
- 4 motion confirmed: J150440.15+113820.5, J145504.67+150846.1, J111121.58-221331.9,
  J121437.82-100335.1 (W2 13.7-15.4, W1-W2 0.18-0.38, 0.31-0.46"/yr).
- 16 no motion signal: the CatWISE motion is probably spurious.
- 26 unclear: mostly bright sources where the stack is dominated by static residuals.
273 leads move too slowly for this method.

Best next step for the 4 confirmed movers: look for them in Pan-STARRS / Legacy Survey /
2MASS images and get a J-W2 colour; that is step 2 of confirmation.

## Step-2 follow-up (2MASS, Pan-STARRS), 2026-12-09 evening

**The 4 confirmed movers are not new brown dwarfs.** Each lies 3-5" from a much brighter
star (2MASS J = 12.0-13.3; Pan-STARRS colours of an M dwarf). The motion is real but
belongs to that star; the lead is a faint WISE side-detection of it. Our bright-star
halo cut only looks at Gaia stars brighter than G = 15, which these neighbours are not.

**All 319 leads against 2MASS** (nearest source within 9"):
- 53 have a 2MASS star much brighter than the lead (J - W2 < 0.5): side-detections of
  brighter stars, like the 4 above.
- 25 have J - W2 >= 2, the colour range of late-M and L dwarfs (but also of galaxies).
  Pan-STARRS shapes: 13 extended (galaxies), 9 no Pan-STARRS data, **3 point-like with
  i - z 1.3-1.45** (late-M / early-L colours):
  J110225.84-171653.1, J105350.52-124945.2, J120432.41-110248.1.
- 113 have no 2MASS counterpart (fainter than J ~ 17).

**Short list for a closer look:** the 3 point-like red sources above. Their motions are
small (0.11-0.23"/yr) and not independently confirmed. Next checks: Legacy Survey images
and a Gaia DR4 look at the exact position.

**Lessons for the next version:** reject leads within ~6" of a brighter 2MASS or
Pan-STARRS star (not just Gaia G <= 15), and reject extended sources by Pan-STARRS shape.
Together these would remove about 70 of the 319 leads, mostly false.

## Short-list verdicts (step 2: motion across surveys, colours, Gaia DR4), 2026-12-09

Offsets are each survey's position minus the CatWISE position (epoch 2015.4), in arcsec (east, north).
None of the 3 is in UltracoolSheet v2.1.0, SIMBAD (CfA mirror, 30" cone) or the 13 VizieR
brown-dwarf lists checked earlier.

| Lead | CatWISE pm (mas/yr) | 2MASS (~2000) | AllWISE (2010) | Pan-STARRS (2012) | Colours | Gaia DR4 | Verdict |
|---|---|---|---|---|---|---|---|
| J105350.52-124945.2 | (-7, -105) | (-0.23, +2.03) | consistent | consistent | J-K 1.65, J-W2 2.19, i-z 1.43, z-y 0.97, point-like | plx 13.1 +/- 1.9 mas (~76 pc), pm (9, -102), G 21.0, RUWE 1.01 | **Strong candidate.** Real motion confirmed by Gaia; M_G ~16.6 fits late-M/early-L; red J-K hints at a young or dusty L |
| J110225.84-171653.1 | (-177, +141) | (+2.49, -1.64) | (+0.66, -0.52) | (+0.43, -0.41) | J-K 0.99, J-W2 2.01, i-z 1.45, z-y 0.94, point-like | G 21.1, 2-parameter only (no parallax) | **Candidate.** Motion consistent over 15 yr; colours late-M/early-L; fast for its likely distance (possible thick-disc/halo object) |
| J120432.41-110248.1 | (-146, +18) | (+1.73, -0.34), J 17.18 low quality | consistent | consistent | J-K 1.70, J-W2 2.06, i-z 1.33, z-y 0.82, point-like | none within 5" | **Weaker candidate.** Motion consistent; colours noisy (2MASS near its limit) |

All three are real moving, point-like, red sources: probable late-M or early-L dwarfs at
roughly 50-150 pc. None is "nearby" in the <20 pc sense and none is a confirmed brown dwarf:
the spectral type needs a near-infrared spectrum. They remain leads.
