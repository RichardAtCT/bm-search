# v5 trial: shift-and-stack of single WISE exposures (practice fields only)

Code: `src/shift_stack.py`; fake grid: `tools/v5_fake_grid.py`, results `fake_grid.csv`.

**Data.** The time-resolved unWISE coadds (one deep image per half-year) are not reachable
(their host, unwise.me/tr_neo2, timed out on 2026-12-09). Instead the trial builds its own
per-visit images from IRSA's single WISE/NEOWISE exposures (2010 cryogenic + NEOWISE
2013-2024): about 22 visits and 270 W2 frames per position, cut out 2' across.

**Method.** One clipped-mean image per visit, a static template (median over visits)
subtracted, then the visits shifted back along each trial motion (grid 0.1"/yr steps
out to 2"/yr) and added; S/N from a Gaussian matched filter with the noise measured on
the stack.

**Fakes** (2 practice-field spots, 48 fakes, Gaussian PSF, epoch-level injection
calibrated to frame-level injection). Fraction found by a blind search of the cutout
(right place within 4", right motion within 0.3"/yr):

| W2 | 0.3"/yr | 0.6"/yr | 1.2"/yr |
|---|---|---|---|
| 15.0 | 0/4 | 4/4 | 4/4 |
| 15.5 | 0/4 | 2/4 | 3/4 |
| 16.0 | 2/4 | 4/4 | 4/4 |
| 16.5 | 0/4 | 3/4 | 3/4 |

The largest noise peak in a fake-free cutout was S/N about 4.

**Real faint fast known dwarfs in the practice fields** (all three with W2 > 15.5 and
motion >= 0.4"/yr):
- WISEA J105917.38+285729.3, T7.5, W2 15.7: found blind, S/N 11, right motion.
- SDSS J033456.32+010618.7, L0.5, W2 15.6: found blind, S/N 6.3, right motion.
- J032507.78+033127.9, T8, W2 16.6: not found (S/N 3.7 at its CatWISE motion).

**Reading.** The method works, but real objects come out about half a magnitude
shallower than the Gaussian fakes suggest: a realistic reach is W2 about 16 for movers
of 0.5"/yr or more, against 15.5 now. Motions below about 0.3"/yr are absorbed by the
static template (they move less than a PSF in 14 years), so it cannot help the slow
faint misses.

**Cost is the blocker for a blind search.** Each 2' spot needs ~270 cutout requests
(~45 s). A 100 deg² field would need ~90,000 spots, or the full frames (~100 GB per
field). As a targeted check, CatWISE gives ~5,000 faint red "movers" per field (W2
15.5-17, W1-W2 >= 1, motion >= 0.4"/yr), mostly noise: ~60 hours per field.

**Options.** (1) Use it as a second, independent motion check on a short list (the
v4 leads, or faint T-colour movers that unTimely also sees moving). (2) Ask the unWISE
team for the time-resolved coadds, which would make a proper blind search possible.
