# Gaia DR4 proper-motion-cleaned tests of Serpens-24 and CorBor-Serpens (exploratory, post-freeze)

Not preregistered. Run 2026-12-20 after the frozen search, to dig into the two inconclusive targeted tests.

## Method
- DR11 stars from the frozen targeted test (`runs/targets/{name}_stars.parquet`, same isochrone filters and masks,
  Pal 5 tail masked 1 deg) matched within 1" to Gaia DR4 (`gaiadr4.gaia_source`, ESA archive), G < 20.7,
  parallax - 3 sigma < 0.2 mas, ruwe < 1.4. Cones of 1.5 deg every 2.5 deg along the track, phi2 -7.5..+7.5.
- Keep stars whose PM lies within sqrt(0.5^2 + (2 sigma_pm)^2) mas/yr of the track PM at their phi1
  (Serpens-24: discovery orbit model; CorBor-Serpens: our galpy orbit).
- Same Gaussian-plus-background phi2 fit as the frozen test (sigma 0.8 deg Serpens-24, 0.49 deg CorBor).
- Nulls: the same fit with the PM window moved by 2 mas/yr (4 shifts) and by 1.5 / 2.25 mas/yr at 6 angles each
  (12 shifts): 16 nulls per stream. Colour control: red1 (+0.20 in g-r) filter with the track PM window.

## Results
| | track, on-isochrone | track, red1 control | 16 PM-shifted nulls (on) |
|---|---|---|---|
| Serpens-24 | A = 2.6 +- 0.6 stars/deg, Z = 4.35 (139 in band) | -0.1 +- 0.5, Z = -0.2 | max Z 3.41, mean ~0.9, sd 1.4; none >= 4.35 |
| CorBor-Serpens | A = 2.1 +- 0.6, Z = 3.37 | 1.5 +- 0.6, Z = 2.73 | max Z 3.48, sd 1.35 |

- Serpens-24: the excess is spread along the track (7 of 9 four-degree phi1 bins positive), is not near the
  Pal 5 tail (its PM is >2 mas/yr away), and has no red-control counterpart. It exceeds all 16 nulls, but the
  nulls scatter wider than unit Gaussian, so the calibrated significance is about 2.4 sigma (empirical p < 1/16).
  About 90 extra G < 20.7 stars over 36 deg is in line with what the discovery Gaia excess implies.
- CorBor-Serpens: the track value sits inside the null range and the red control rises with it. No support.

## Caveats
- The Serpens-24 track and PM come from the discovery's own Gaia DR4 data, so this check is not independent of
  the discovery; what it adds is an independent DECam colour selection. The faint DR11 stars beyond Gaia
  (g 21-23.2), which would be the independent test, remain inconclusive (see summary.md).
