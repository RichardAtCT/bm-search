# SPHEREx spectra of our candidates (2026-12-31)

We extracted 0.75-5 micron spectra from SPHEREx DR1 + QR3 for the 41 published candidates and 11 candidate companions
(330-790 images each) and compared them with known dwarfs extracted the same way. The method was fixed before the
candidates were typed (`prereg/spherex_typing.md`). These are types from very low-resolution spectra. Unlisted objects remain candidates.

## The 41 candidates (`targets.csv`)

- **37 match an ultracool dwarf** (M7 to L5): 25 come out L0 or later, 19 of those L2 or later; 12 come out M7-M9.5.
- **1 is an unusually red late L:** J1348-2712. No normal template fits; a young L7 template does. A published spectrum says L6 gamma.
- **2 are galaxies, not dwarfs:** J1223-3437 sits on the disc of a spiral galaxy; J0249-3630 is a small galaxy.
- **1 is too faint to type:** J0052+3051 is seen only beyond 3.9 microns, which is what a T dwarf would do, but that is not a type.

Quoted error: about 1 subtype (68%), 2 subtypes (90%). For W2 > 14.5: 1.1 and 2.4. Objects within a subtype or so of L0 can
be either M or L: about 1 in 5 controls measured as L0-L2.9 have published M types.

## Checks

- 67 known dwarfs (W2 13.3-15.4): median offset 0.0, robust scatter 0.95 subtypes, 93% within 2 (`control_test.png`).
- Published ground-based types (Honaker et al. 2026) against ours: J0443 L3 / L3, J0843 L1.5 / L2, J1351 L3 / L2.5,
  J1359 L3 / L4.5, J1348 L6 gamma / flagged as young-looking late L.
- SPHEREx 4.6 micron fluxes agree with CatWISE W2 to 0.15 mag for all 37.
- None of the 52 targets is within 20" of an entry in the 16,917-row table of Gagne et al. 2026.

## The 11 companions

Tested by planting fake dwarfs at the same distance on the other side of each host (`companion_fakes.csv`).

- **Typed:** J1957-7639 L5.5; Gaia DR4 828682333108939008 L3; Gaia DR4 1144720762773183744 M8.5.
- **Tentative** (below our S/N cut, but fakes come back correctly): J2330-0838 L5; Gaia DR4 4753443514271469568 L2;
  Gaia DR4 7115661298680064 L1.
- **Not measurable** (host glare): Gaia DR4 3758803305552601088 (by LP 671-61), 1650434611912005632, 1045107934168312192,
  299700966784391552, 6541642840039252992.

A matching spectrum does not show that a companion is bound to its host.

## Limits

- Youth or low metallicity can't be read reliably from this fit: the published young and subdwarf templates "win" for
  22 of 67 normal controls. J1348 is the exception because the mismatch is huge.
- Published M8/M9 templates did not fit known M8-M9 dwarfs in our extraction, so we built our own (M6-L7).
- J1819+4152 passes only just (reduced chi-square 1.99, limit 2). M6 is the earliest type we can assign.
- One candidate (J0443) was typed during code testing, before the method was fixed. The galaxy, young and T-dwarf
  verdicts came from looking at objects that failed the fixed cuts.
