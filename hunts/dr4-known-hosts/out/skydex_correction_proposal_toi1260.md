# Proposed correction to the live Skydex entry gaia-dr4-known-planet-hosts-census (NOT submitted)

Drafted 2026-12-20 by an independent review. Submitting needs Richard's approval.

## What changes

The entry says the archival HARPS-N RVs "show a +26 to +36 m/s/yr trend" that supports the ESA candidate
outer companion of TOI-1260. That slope and its error (+26.4 +- 4.4) come from a white-noise fit. TOI-1260
is an active K dwarf (rotation ~30-34 d) and both RV papers on it model activity with a Gaussian process.
Refitting the same 33 RVs with a quasi-periodic GP (`scripts/toi1260_rv_gp.py`, `out/toi1260_rv_gp.json`):

- with GP hyperparameters fitted freely, adding a slope improves the log-likelihood by only 0.46
  (no slope is needed once activity is modelled);
- with the rotation period fixed at 32 d and coherence times of 20-200 d, the slope is +15 to +45 m/s/yr
  with errors of 20-32 m/s/yr (about 1 sigma).

So the archival RVs are consistent with the Gaia orbit prediction (|slope| 5-147 m/s/yr) but also with no
trend. They neither support nor refute the companion. The DR4 astrometric signal itself (dlnL 65.7, 2/80
field controls) is unchanged.

## Suggested wording

Claim: replace "archival HARPS-N RVs of TOI-1260 show a +26 to +36 m/s/yr trend matching the ESA candidate
outer companion (predicted |slope| ~32 m/s/yr)" with "an independent refit of the ESA candidate outer
companion of TOI-1260 (dlnL 65.7); the 152-day archival HARPS-N RV set is too short and too
activity-dominated to test it".

Corrections section line:
- 2026-12-20: The TOI-1260 RV trend (+26 +- 4 m/s/yr) was fitted with white noise. With stellar activity
  modelled as a quasi-periodic Gaussian process, as in Georgieva et al. 2021 and Lam et al. 2023, the slope
  is +15 to +45 +- 20-32 m/s/yr and adding a slope does not improve the fit (delta lnL 0.46). The RVs are
  consistent with the Gaia DR4 orbit but do not support it. The summary row, plot caption and Inferred
  section are changed to match.

## Second, smaller point (HD 35759 b)

The ~5 MJ "true-mass hint" is the best of 31 RV planets fitted. 0/25 controls and 0/37 period scrambles
exceed it, which bounds the per-planet false-alarm probability at about 1/26 to 1/38, so among 31 planets
roughly one such hint is expected by chance. Suggested wording: "the strongest of 31 RV-constrained fits;
not significant after allowing for the 31 trials".
