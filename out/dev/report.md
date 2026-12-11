# Field `dev` (dev)

Centre RA 159.230769, Dec 30.0, radius 5.642 deg (99.9 deg²). Code version `c8a73eab26`.

## Recovery

- Known L/T/Y dwarfs in field: **32**; inside the limits (W2 ≤ 15.5, μ ≥ 0.1″/yr): **18**.
- Recovered inside limits: **18/18** = **100%** (68% interval 95–100%; target 80%).
- Recovered of all known in field (raw): 20/32.

![recovery vs W2](recovery_by_w2.png) ![recovery vs motion](recovery_by_pm.png)

## Survivors and false positives

- Pre-filtered CatWISE sources: 193042; survivors of all cuts: 97 (20 known, 77 not in the reference lists).
- Labelled false positives: 10 = **0.100 per deg²** (upper bound if every unknown is false: 0.771 per deg²).
- Labels: {'lead': 27, 'known in SIMBAD': 22, 'check': 18, 'image artefact': 7, 'bad astrometry': 2, 'ordinary star': 1} (0 confirmed by eye; the rest are automatic proposals).

![reduced proper motion diagram](rpm_diagram.png)

## Misses inside the limits

None.

Full list including objects outside the limits: `misses.csv`.

## Unlisted candidates (leads, not discoveries)

Label `lead`: nothing in the reference lists, SIMBAD or Gaia. Label `check`: ambiguous (for example a SIMBAD high-motion star with no spectral type). Both need the eye check.

| rank | label | CatWISE name | W2 | W1−W2 | μ (″/yr) | H_W2 | note |
|---|---|---|---|---|---|---|---|
| 1 | check | J104348.44+264841.5 | 15.43 | 0.55 | 0.582 | 19.25 | SIMBAD LP  316-558 (PM*, SpT dM4.5) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=160.95187&dec=26.81150&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 2 | check | J104220.49+335508.7 | 15.15 | 0.77 | 0.642 | 19.18 | SIMBAD Gaia DR3 749967745910978304 (PM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=160.58556&dec=33.91897&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 4 | lead | J103714.48+250943.0 | 15.26 | 0.27 | 0.467 | 18.61 | no Gaia DR3 counterpart; W2=15.26, W1-W2=0.27, mu=0.467+/-0.030"/yr, H_W2=18.61; http://byw.tools/wiseview#ra=159.31040&dec=25.16195&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 8 | lead | J102921.42+281756.8 | 15.26 | 0.34 | 0.389 | 18.20 | no Gaia DR3 counterpart; W2=15.26, W1-W2=0.34, mu=0.389+/-0.019"/yr, H_W2=18.20; http://byw.tools/wiseview#ra=157.33924&dec=28.29914&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 11 | check | J103521.83+290750.5 | 15.46 | 0.35 | 0.282 | 17.71 | SIMBAD UCAC4 596-048356 (PM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=158.84100&dec=29.13072&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 12 | lead | J104832.59+315005.8 | 14.49 | 0.27 | 0.428 | 17.65 | no Gaia DR3 counterpart; W2=14.49, W1-W2=0.27, mu=0.428+/-0.018"/yr, H_W2=17.65; http://byw.tools/wiseview#ra=162.13586&dec=31.83497&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 13 | lead | J101744.77+293111.4 | 15.18 | 0.48 | 0.293 | 17.52 | SIMBAD FIRST J101745.1+293106 (rG, SpT -) (non-stellar type, check); no Gaia DR3 counterpart; W2=15.18, W1-W2=0.48, mu=0.293+/-0.021"/yr, H_W2=17.52; http://byw.tools/wiseview#ra=154.43655&dec=29.51987&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 14 | lead | J104405.26+302936.8 | 14.96 | 0.53 | 0.281 | 17.20 | no Gaia DR3 counterpart; W2=14.96, W1-W2=0.53, mu=0.281+/-0.016"/yr, H_W2=17.20; http://byw.tools/wiseview#ra=161.02195&dec=30.49357&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 15 | lead | J104306.01+271604.3 | 15.17 | 0.64 | 0.250 | 17.17 | no Gaia DR3 counterpart; W2=15.17, W1-W2=0.64, mu=0.250+/-0.022"/yr, H_W2=17.17; http://byw.tools/wiseview#ra=160.77500&dec=27.26790&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 16 | check | J103101.48+325946.3 | 15.24 | 0.44 | 0.235 | 17.10 | Gaia 748544836131099776 at 2.43" has motion 0.002"/yr vs CatWISE 0.235"/yr (possibly an unrelated neighbour); http://byw.tools/wiseview#ra=157.75623&dec=32.99620&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 20 | lead | J104224.36+325043.6 | 14.82 | 0.43 | 0.258 | 16.88 | no Gaia DR3 counterpart; W2=14.82, W1-W2=0.43, mu=0.258+/-0.023"/yr, H_W2=16.88; http://byw.tools/wiseview#ra=160.60148&dec=32.84549&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 21 | check | J110115.10+292459.6 | 15.04 | 0.23 | 0.228 | 16.83 | SIMBAD Gaia DR3 733103848880786560 (PM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=165.31295&dec=29.41657&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 27 | check | J101656.15+285631.6 | 14.52 | 0.36 | 0.249 | 16.50 | SIMBAD Gaia DR3 741240544164660608 (PM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=154.23400&dec=28.94205&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 30 | lead | J105530.98+324804.7 | 14.84 | 0.26 | 0.199 | 16.33 | Gaia match G=21.26, plx=nan mas; W2=14.84, W1-W2=0.26, mu=0.199+/-0.020"/yr, H_W2=16.33; http://byw.tools/wiseview#ra=163.87910&dec=32.80128&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 34 | check | J104810.13+320338.3 | 14.40 | 0.20 | 0.217 | 16.09 | SIMBAD 2MASS J10481037+3203387 (LM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=162.04226&dec=32.06066&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 35 | check | J104606.16+314324.3 | 14.01 | 0.19 | 0.256 | 16.05 | SIMBAD Gaia DR3 737487120704428032 (PM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=161.52568&dec=31.72343&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 36 | lead | J103401.12+343006.8 | 14.80 | 0.20 | 0.169 | 15.94 | Gaia match G=20.44, plx=8.20 mas; W2=14.80, W1-W2=0.20, mu=0.169+/-0.013"/yr, H_W2=15.94; http://byw.tools/wiseview#ra=158.50468&dec=34.50190&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 38 | lead | J102557.99+274823.1 | 14.57 | 0.34 | 0.186 | 15.91 | no Gaia DR3 counterpart; W2=14.57, W1-W2=0.34, mu=0.186+/-0.017"/yr, H_W2=15.92; http://byw.tools/wiseview#ra=156.49166&dec=27.80644&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 40 | check | J110228.20+300233.3 | 13.65 | 0.15 | 0.263 | 15.76 | SIMBAD 2MASS J11022852+3002341 (LM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=165.61752&dec=30.04259&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 45 | lead | J105538.12+305442.8 | 15.13 | 0.16 | 0.119 | 15.51 | SIMBAD LEDA 1923413 (G, SpT -) (non-stellar type, check); no Gaia DR3 counterpart; W2=15.13, W1-W2=0.16, mu=0.119+/-0.014"/yr, H_W2=15.51; http://byw.tools/wiseview#ra=163.90886&dec=30.91190&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 47 | lead | J102513.08+300336.4 | 14.78 | 0.21 | 0.135 | 15.43 | Gaia match G=20.40, plx=7.04 mas; W2=14.78, W1-W2=0.21, mu=0.135+/-0.013"/yr, H_W2=15.43; http://byw.tools/wiseview#ra=156.30454&dec=30.06014&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 49 | lead | J102116.18+333804.2 | 14.49 | 0.19 | 0.148 | 15.34 | Gaia match G=20.30, plx=8.57 mas; W2=14.49, W1-W2=0.19, mu=0.148+/-0.011"/yr, H_W2=15.34; http://byw.tools/wiseview#ra=155.31742&dec=33.63452&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 51 | check | J104924.38+341151.9 | 14.97 | 0.33 | 0.117 | 15.31 | SIMBAD Gaia DR3 738390468291097216 (PM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=162.35163&dec=34.19777&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 53 | lead | J104644.79+255503.9 | 14.19 | 0.19 | 0.157 | 15.18 | SIMBAD LEDA  213731 (AG?, SpT -) (non-stellar type, check); no Gaia DR3 counterpart; W2=14.19, W1-W2=0.19, mu=0.157+/-0.009"/yr, H_W2=15.18; http://byw.tools/wiseview#ra=161.68663&dec=25.91777&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 55 | lead | J110146.75+305329.3 | 14.86 | 0.27 | 0.113 | 15.13 | no Gaia DR3 counterpart; W2=14.85, W1-W2=0.27, mu=0.113+/-0.014"/yr, H_W2=15.13; http://byw.tools/wiseview#ra=165.44480&dec=30.89150&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 58 | check | J103359.97+315215.1 | 13.99 | 0.24 | 0.151 | 14.89 | SIMBAD Gaia DR3 748235426687124608 (PM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=158.49990&dec=31.87086&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 62 | lead | J102457.69+281116.3 | 14.35 | 0.37 | 0.117 | 14.70 | SIMBAD LEDA 1828768 (G, SpT -) (non-stellar type, check); Gaia match G=20.90, plx=nan mas; W2=14.35, W1-W2=0.37, mu=0.117+/-0.014"/yr, H_W2=14.70; http://byw.tools/wiseview#ra=156.24037&dec=28.18787&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 65 | check | J105701.39+303840.5 | 14.54 | 0.27 | 0.103 | 14.61 | SIMBAD Gaia DR3 733466923941753856 (PM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=164.25581&dec=30.64458&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 69 | check | J105518.16+274154.3 | 12.84 | 0.23 | 0.216 | 14.52 | SIMBAD 2MASS J10551837+2741561 (LM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=163.82570&dec=27.69844&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 76 | lead | J103246.72+311000.6 | 13.45 | 0.56 | 0.113 | 13.73 | Gaia match G=20.42, plx=nan mas; W2=13.45, W1-W2=0.56, mu=0.113+/-0.007"/yr, H_W2=13.73; http://byw.tools/wiseview#ra=158.19467&dec=31.16684&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 77 | check | J103419.49+251209.4 | 12.59 | 0.17 | 0.167 | 13.70 | SIMBAD UCAC4 577-046034 (**, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=158.58125&dec=25.20264&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 79 | lead | J103401.97+295059.7 | 13.44 | 0.15 | 0.104 | 13.53 | Gaia match G=17.73, plx=nan mas; W2=13.44, W1-W2=0.15, mu=0.104+/-0.006"/yr, H_W2=13.53; http://byw.tools/wiseview#ra=158.50824&dec=29.84992&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 81 | lead | J102355.56+291358.1 | 13.44 | 0.18 | 0.103 | 13.51 | Gaia match G=17.55, plx=-0.30 mas; W2=13.44, W1-W2=0.18, mu=0.103+/-0.007"/yr, H_W2=13.51; http://byw.tools/wiseview#ra=155.98151&dec=29.23283&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 82 | lead | J102143.31+264544.0 | 12.39 | 0.22 | 0.157 | 13.36 | Gaia match G=17.04, plx=2.13 mas; W2=12.39, W1-W2=0.22, mu=0.157+/-0.004"/yr, H_W2=13.36; http://byw.tools/wiseview#ra=155.43050&dec=26.76224&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 83 | lead | J102310.91+273415.5 | 12.71 | 0.21 | 0.133 | 13.33 | Gaia match G=18.52, plx=nan mas; W2=12.71, W1-W2=0.21, mu=0.133+/-0.006"/yr, H_W2=13.33; http://byw.tools/wiseview#ra=155.79546&dec=27.57099&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 86 | lead | J101958.14+311648.3 | 12.41 | 0.19 | 0.146 | 13.23 | Gaia match G=16.73, plx=nan mas; W2=12.41, W1-W2=0.19, mu=0.146+/-0.005"/yr, H_W2=13.23; http://byw.tools/wiseview#ra=154.99226&dec=31.28012&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 88 | lead | J102657.65+340118.3 | 12.63 | 0.22 | 0.102 | 12.69 | Gaia match G=17.01, plx=nan mas; W2=12.63, W1-W2=0.22, mu=0.102+/-0.005"/yr, H_W2=12.69; http://byw.tools/wiseview#ra=156.74024&dec=34.02175&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 89 | lead | J104113.89+342844.5 | 12.51 | 0.16 | 0.107 | 12.65 | Gaia match G=16.69, plx=nan mas; W2=12.51, W1-W2=0.16, mu=0.107+/-0.005"/yr, H_W2=12.65; http://byw.tools/wiseview#ra=160.30792&dec=34.47905&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 90 | check | J104413.09+321012.8 | 12.21 | 0.19 | 0.122 | 12.63 | SIMBAD 2MASS J10441320+3210140 (LM*, SpT M6V) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=161.05459&dec=32.17024&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 91 | check | J102552.05+280857.7 | 10.61 | 0.19 | 0.232 | 12.44 | SIMBAD LP  316-149 (PM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=156.46690&dec=28.14938&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 92 | check | J103306.51+283746.2 | 10.49 | 0.16 | 0.217 | 12.18 | SIMBAD LP  316-277 (PM*, SpT M) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=158.27715&dec=28.62954&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 94 | lead | J104452.28+273052.9 | 11.28 | 0.15 | 0.121 | 11.70 | Gaia match G=15.21, plx=nan mas; W2=11.28, W1-W2=0.15, mu=0.121+/-0.004"/yr, H_W2=11.70; http://byw.tools/wiseview#ra=161.21786&dec=27.51470&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 95 | lead | J105450.37+265444.0 | 11.23 | 0.17 | 0.119 | 11.60 | Gaia match G=15.29, plx=nan mas; W2=11.23, W1-W2=0.17, mu=0.119+/-0.004"/yr, H_W2=11.60; http://byw.tools/wiseview#ra=163.70990&dec=26.91224&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 96 | lead | J103046.69+311844.4 | 10.55 | 0.19 | 0.150 | 11.42 | Gaia match G=14.95, plx=nan mas; W2=10.55, W1-W2=0.19, mu=0.150+/-0.004"/yr, H_W2=11.42; http://byw.tools/wiseview#ra=157.69455&dec=31.31236&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 97 | check | J103440.35+352537.4 | 10.71 | 0.16 | 0.136 | 11.38 | SIMBAD 2MASS J10344051+3525375 (*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=158.66816&dec=35.42706&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
