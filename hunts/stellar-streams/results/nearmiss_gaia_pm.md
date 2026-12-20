# Gaia DR4 PM check of the 34 near-miss groups (exploratory, post-freeze)

Unknown held-out groups with 7 <= Z (34, below the frozen threshold 9.42 or vetoed) were each given the Gaia DR4
proper-motion coherence test from `src/gaia_pm.py` (0.6 deg cones every 1 deg along the segment's highest-Z
member, on-isochrone at the segment DM; off tracks at phi2 = +-3 deg, null tracks at +-6 deg). As a reference,
the same test ran on 14 of the top control-variant (red colour filter) groups. Table: `nearmiss_gaia_pm.csv`.

| | groups | median Z_pm | Z_pm > 4 | beats both null tracks |
|---|---|---|---|---|
| near-misses | 34 | 3.05 | 3 | 3 |
| controls | 14 | 3.01 | 1 | 2 |

- Group 13 (RA 314.6, Dec -13.6, DM 17.0): Z_pm 27 at (-1.4, -3.2) mas/yr. The track passes 0.41 deg from the
  globular cluster M72 (NGC 6981, PM -1.27, -3.36). Removing Gaia stars within 0.5 deg of M72 drops Z_pm to 2.7.
  Explained by M72 (the DR11 search mask is only 0.3 deg).
- Groups 50 and 51 (Dec +33, Z_pm 6.6 and 6.4): at the northern edge of the DR11 south footprint, where one null
  track is empty (Z_null 0) and the other gives 6.2-6.6. A control group at the same edge gives 6.1. Edge effect.
- Every other near-miss has Z_pm 2.5-3.9, the same as the controls.

Verdict: no near-miss shows a proper-motion signal beyond what controls give. This supports the frozen null.
