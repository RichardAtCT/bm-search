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
