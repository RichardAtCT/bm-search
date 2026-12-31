# SPHEREx typing of our own candidates: method, fixed before typing the candidates

Fixed on 2026-12-31 after the control test and before any candidate except J044322.24-083802.0 was typed.
(That one was used as a smoke test of the download code and came out near L3 with the published templates.)

- **Data:** every DR1 and QR3 spectral image at each position (IRSA). Forced PSF photometry, target and catalogued
  neighbours fitted together at fixed positions (`src/spherex/photometry.py`). Negative fluxes are kept.
- **Templates:** M6-L7, built from 83 bright known dwarfs with the same extraction (`templates.py`).
- **Control test:** 67 other known dwarfs, W2 13.3-15.4, M6-L6. Median offset 0.0 subtypes, robust scatter 0.95,
  69% within 1 subtype, 93% within 2.
- **Quoted error:** from the control test, not from the fit, which is far too optimistic.
- **A type is reported only if** median S/N per channel >= 5, reduced chi-square <= 2, and the flux in the WISE W2 band
  agrees with CatWISE within 30%. Otherwise the object is listed as "no usable type" with the reason.
- **Flagged as blended** if a Gaia or CatWISE neighbour in the fit lies within 6.2" (one SPHEREx pixel).
- **Edges:** 6.0 means "M6 or earlier"; 17.0 means "L7 or later" and is refitted with the published T templates.
- **Independent check:** five candidates were typed from ground-based spectra by Honaker et al. 2026
  (arXiv:2612.08216): J0443-0838 L3, J0843+4640 L1.5, J1348-2712 L6 gamma, J1351-1015 L3, J1359-0446 L3.
- **Companions:** a type is trusted only if a fake L dwarf placed at the same separation on the other side of the host
  is recovered within 2 subtypes and 30% in flux.
