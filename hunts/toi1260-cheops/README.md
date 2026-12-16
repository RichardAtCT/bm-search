# TOI-1260 outer companion: CHEOPS transit scoping (2026-12-16)

Can CHEOPS catch a transit of the Gaia DR4 outer companion of TOI-1260 (Gaia-ASOI-00114, P ~1595 d, e ~0.57, i 88.1 +- 4.0 deg, ~3 MJ)?

- `scripts/transit_windows.py`: Monte Carlo over the DR4 Orbital and OrbitalAlternative solutions (formal errors, no covariances). The 2020 HARPS-N trend (+26 to +36 m/s/yr) picks the Gaia omega + 180 branch (evidence weight 0.31 vs 0.001), which fixes which conjunction is the transit. Gives transit windows, P(transit) and duration.
- `scripts/tess_*.py`: TESS SPOC 2-min light curves (S14, 21, 41, 47, 48, 74, 75), detrended, inner planets masked, box search 3-18 h. No dip deeper than ~0.2%; a ~1.1 RJ companion would give ~2.5%.
- `scripts/window_tess.py`: conditions the transit windows on the TESS non-detection and asks how much of the next-transit probability any 8-day (~120 CHEOPS orbits) window catches.

Result: P(transit) ~3.5% given the DR4 inclination; next transit spread over 2027-2031 (50% interval ~3 yr); the best 8-day window holds ~1% of it. A CHEOPS transit search is not feasible until RVs refine the ephemeris. Outer companion is a lead, not a confirmed planet.
