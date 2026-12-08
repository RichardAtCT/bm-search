# Field `dev` (dev)

Centre RA 159.230769, Dec 30.0, radius 5.642 deg (99.9 deg²). Code version `38e3851c94`.

## Recovery

- Known L/T/Y dwarfs in field: **32**; inside the limits (W2 ≤ 15.5, μ ≥ 0.1″/yr): **18**.
- Recovered inside limits: **15/18** = **83%** (68% interval 73–90%; target 80%).
- Recovered of all known in field (raw): 16/32.

![recovery vs W2](recovery_by_w2.png) ![recovery vs motion](recovery_by_pm.png)

## Survivors and false positives

- Pre-filtered CatWISE sources: 160971; survivors of all cuts: 74 (16 known, 58 not in the reference lists).
- Labelled false positives: 3 = **0.030 per deg²** (upper bound if every unknown is false: 0.580 per deg²).
- Labels: {'lead': 30, 'known in SIMBAD': 15, 'check': 10, 'bad astrometry': 3} (0 confirmed by eye; the rest are automatic proposals).

![reduced proper motion diagram](rpm_diagram.png)

## Misses inside the limits

| object | SpT | W2 | μ (″/yr) | reason |
|---|---|---|---|---|
| SDSS J104121.86+244228.0 | L0 | 14.63 | 0.139 | W1-W2 0.18 < pre-filter 0.2 |
| J101715.05+295158.0 | L0.5 | 14.95 | 0.172 | W1-W2 0.18 < pre-filter 0.2 |
| J103516.42+344540.8 | L4.5 | 15.17 | 0.159 | W1-W2 0.18 < pre-filter 0.2 |

Full list including objects outside the limits: `misses.csv`.

## Unlisted candidates (leads, not discoveries)

Label `lead`: nothing in the reference lists, SIMBAD or Gaia. Label `check`: ambiguous (for example a SIMBAD high-motion star with no spectral type). Both need the eye check.

| rank | label | CatWISE name | W2 | W1−W2 | μ (″/yr) | H_W2 | note |
|---|---|---|---|---|---|---|---|
| 1 | lead | J104457.20+264834.3 | 15.09 | 0.33 | 0.807 | 19.63 | no Gaia DR3 counterpart; W2=15.09, W1-W2=0.33, mu=0.807+/-0.034"/yr, H_W2=19.63; http://byw.tools/wiseview#ra=161.23807&dec=26.80971&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 2 | lead | J101902.39+313245.2 | 15.37 | 0.22 | 0.624 | 19.35 | no Gaia DR3 counterpart; W2=15.37, W1-W2=0.22, mu=0.624+/-0.062"/yr, H_W2=19.35; http://byw.tools/wiseview#ra=154.76017&dec=31.54574&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 3 | check | J104348.44+264841.5 | 15.43 | 0.55 | 0.582 | 19.25 | SIMBAD LP  316-558 (PM*, SpT dM4.5) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=160.95187&dec=26.81150&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 4 | lead | J102028.77+275944.6 | 15.16 | 0.28 | 0.651 | 19.23 | no Gaia DR3 counterpart; W2=15.16, W1-W2=0.28, mu=0.651+/-0.048"/yr, H_W2=19.23; http://byw.tools/wiseview#ra=155.12010&dec=27.99595&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 5 | check | J104220.49+335508.7 | 15.15 | 0.77 | 0.642 | 19.18 | SIMBAD Gaia DR3 749967745910978304 (PM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=160.58556&dec=33.91897&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 6 | lead | J103714.48+250943.0 | 15.26 | 0.27 | 0.467 | 18.61 | no Gaia DR3 counterpart; W2=15.26, W1-W2=0.27, mu=0.467+/-0.030"/yr, H_W2=18.61; http://byw.tools/wiseview#ra=159.31040&dec=25.16195&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 8 | lead | J110149.18+284116.3 | 15.41 | 0.36 | 0.398 | 18.41 | no Gaia DR3 counterpart; W2=15.41, W1-W2=0.36, mu=0.398+/-0.020"/yr, H_W2=18.41; http://byw.tools/wiseview#ra=165.45492&dec=28.68786&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 9 | lead | J104158.33+265016.9 | 15.39 | 0.55 | 0.380 | 18.28 | no Gaia DR3 counterpart; W2=15.39, W1-W2=0.55, mu=0.380+/-0.035"/yr, H_W2=18.28; http://byw.tools/wiseview#ra=160.49308&dec=26.83807&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 10 | lead | J102921.42+281756.8 | 15.26 | 0.34 | 0.389 | 18.20 | no Gaia DR3 counterpart; W2=15.26, W1-W2=0.34, mu=0.389+/-0.019"/yr, H_W2=18.20; http://byw.tools/wiseview#ra=157.33924&dec=28.29914&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 11 | check | J103521.83+290750.5 | 15.46 | 0.35 | 0.282 | 17.71 | SIMBAD UCAC4 596-048356 (PM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=158.84100&dec=29.13072&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 12 | lead | J104832.59+315005.8 | 14.49 | 0.27 | 0.428 | 17.65 | no Gaia DR3 counterpart; W2=14.49, W1-W2=0.27, mu=0.428+/-0.018"/yr, H_W2=17.65; http://byw.tools/wiseview#ra=162.13586&dec=31.83497&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 13 | lead | J101744.77+293111.4 | 15.18 | 0.48 | 0.293 | 17.52 | SIMBAD FIRST J101745.1+293106 (rG, SpT -) (non-stellar type, check); no Gaia DR3 counterpart; W2=15.18, W1-W2=0.48, mu=0.293+/-0.021"/yr, H_W2=17.52; http://byw.tools/wiseview#ra=154.43655&dec=29.51987&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 14 | lead | J104406.79+293815.6 | 15.27 | 0.33 | 0.269 | 17.42 | no Gaia DR3 counterpart; W2=15.27, W1-W2=0.33, mu=0.269+/-0.028"/yr, H_W2=17.42; http://byw.tools/wiseview#ra=161.02831&dec=29.63770&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 15 | lead | J103539.44+281743.9 | 15.16 | 0.44 | 0.279 | 17.38 | no Gaia DR3 counterpart; W2=15.16, W1-W2=0.44, mu=0.279+/-0.030"/yr, H_W2=17.38; http://byw.tools/wiseview#ra=158.91433&dec=28.29558&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 16 | lead | J104405.26+302936.8 | 14.96 | 0.53 | 0.281 | 17.20 | no Gaia DR3 counterpart; W2=14.96, W1-W2=0.53, mu=0.281+/-0.016"/yr, H_W2=17.20; http://byw.tools/wiseview#ra=161.02195&dec=30.49357&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 17 | lead | J103259.69+303051.4 | 15.20 | 0.23 | 0.251 | 17.20 | no Gaia DR3 counterpart; W2=15.20, W1-W2=0.23, mu=0.251+/-0.030"/yr, H_W2=17.20; http://byw.tools/wiseview#ra=158.24874&dec=30.51425&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 18 | lead | J104306.01+271604.3 | 15.17 | 0.64 | 0.250 | 17.17 | no Gaia DR3 counterpart; W2=15.17, W1-W2=0.64, mu=0.250+/-0.022"/yr, H_W2=17.17; http://byw.tools/wiseview#ra=160.77500&dec=27.26790&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 19 | check | J103101.48+325946.3 | 15.24 | 0.44 | 0.235 | 17.10 | Gaia 748544836131099776 at 2.43" has motion 0.002"/yr vs CatWISE 0.235"/yr (possibly an unrelated neighbour); http://byw.tools/wiseview#ra=157.75623&dec=32.99620&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 22 | lead | J105136.82+340157.4 | 15.44 | 0.21 | 0.197 | 16.91 | no Gaia DR3 counterpart; W2=15.44, W1-W2=0.21, mu=0.197+/-0.023"/yr, H_W2=16.91; http://byw.tools/wiseview#ra=162.90345&dec=34.03264&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 24 | lead | J104224.36+325043.6 | 14.82 | 0.43 | 0.258 | 16.88 | no Gaia DR3 counterpart; W2=14.82, W1-W2=0.43, mu=0.258+/-0.023"/yr, H_W2=16.88; http://byw.tools/wiseview#ra=160.60148&dec=32.84549&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 25 | lead | J104511.73+280017.4 | 15.00 | 0.28 | 0.237 | 16.88 | no Gaia DR3 counterpart; W2=15.00, W1-W2=0.28, mu=0.237+/-0.029"/yr, H_W2=16.88; http://byw.tools/wiseview#ra=161.29892&dec=28.00483&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 26 | check | J110115.10+292459.6 | 15.04 | 0.23 | 0.228 | 16.83 | SIMBAD Gaia DR3 733103848880786560 (PM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=165.31295&dec=29.41657&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 30 | lead | J104316.38+250118.3 | 15.16 | 0.39 | 0.203 | 16.71 | no Gaia DR3 counterpart; W2=15.16, W1-W2=0.39, mu=0.203+/-0.024"/yr, H_W2=16.71; http://byw.tools/wiseview#ra=160.81826&dec=25.02171&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 32 | lead | J103237.06+312552.1 | 15.13 | 0.25 | 0.197 | 16.59 | no Gaia DR3 counterpart; W2=15.13, W1-W2=0.25, mu=0.197+/-0.018"/yr, H_W2=16.59; http://byw.tools/wiseview#ra=158.15445&dec=31.43116&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 33 | check | J101656.15+285631.6 | 14.52 | 0.36 | 0.249 | 16.50 | SIMBAD Gaia DR3 741240544164660608 (PM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=154.23400&dec=28.94205&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 35 | lead | J104949.05+325823.5 | 14.62 | 0.26 | 0.222 | 16.35 | SIMBAD [ZBF2015] Arp270  81 (HII, SpT -) (non-stellar type, check); no Gaia DR3 counterpart; W2=14.62, W1-W2=0.26, mu=0.222+/-0.017"/yr, H_W2=16.35; http://byw.tools/wiseview#ra=162.45439&dec=32.97322&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 36 | lead | J105530.98+324804.7 | 14.84 | 0.26 | 0.199 | 16.33 | Gaia match G=21.26, plx=nan mas; W2=14.84, W1-W2=0.26, mu=0.199+/-0.020"/yr, H_W2=16.33; http://byw.tools/wiseview#ra=163.87910&dec=32.80128&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 37 | lead | J101843.64+335624.5 | 15.28 | 0.23 | 0.161 | 16.31 | no Gaia DR3 counterpart; W2=15.28, W1-W2=0.23, mu=0.161+/-0.019"/yr, H_W2=16.31; http://byw.tools/wiseview#ra=154.68103&dec=33.94044&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 39 | lead | J102557.99+274823.1 | 14.57 | 0.34 | 0.186 | 15.91 | no Gaia DR3 counterpart; W2=14.57, W1-W2=0.34, mu=0.186+/-0.017"/yr, H_W2=15.92; http://byw.tools/wiseview#ra=156.49166&dec=27.80644&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 43 | lead | J102513.08+300336.4 | 14.78 | 0.21 | 0.135 | 15.43 | Gaia match G=20.40, plx=7.04 mas; W2=14.78, W1-W2=0.21, mu=0.135+/-0.013"/yr, H_W2=15.43; http://byw.tools/wiseview#ra=156.30454&dec=30.06014&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 46 | check | J104924.38+341151.9 | 14.97 | 0.33 | 0.117 | 15.31 | SIMBAD Gaia DR3 738390468291097216 (PM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=162.35163&dec=34.19777&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 49 | lead | J110146.75+305329.3 | 14.86 | 0.27 | 0.113 | 15.13 | no Gaia DR3 counterpart; W2=14.85, W1-W2=0.27, mu=0.113+/-0.014"/yr, H_W2=15.13; http://byw.tools/wiseview#ra=165.44480&dec=30.89150&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 51 | check | J103359.97+315215.1 | 13.99 | 0.24 | 0.151 | 14.89 | SIMBAD Gaia DR3 748235426687124608 (PM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=158.49990&dec=31.87086&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 55 | lead | J102457.69+281116.3 | 14.35 | 0.37 | 0.117 | 14.70 | SIMBAD LEDA 1828768 (G, SpT -) (non-stellar type, check); Gaia match G=20.90, plx=nan mas; W2=14.35, W1-W2=0.37, mu=0.117+/-0.014"/yr, H_W2=14.70; http://byw.tools/wiseview#ra=156.24037&dec=28.18787&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 57 | check | J105701.39+303840.5 | 14.54 | 0.27 | 0.103 | 14.61 | SIMBAD Gaia DR3 733466923941753856 (PM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=164.25581&dec=30.64458&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 60 | check | J105518.16+274154.3 | 12.84 | 0.23 | 0.216 | 14.52 | SIMBAD 2MASS J10551837+2741561 (LM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=163.82570&dec=27.69844&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 66 | lead | J103246.72+311000.6 | 13.45 | 0.56 | 0.113 | 13.73 | Gaia match G=20.42, plx=nan mas; W2=13.45, W1-W2=0.56, mu=0.113+/-0.007"/yr, H_W2=13.73; http://byw.tools/wiseview#ra=158.19467&dec=31.16684&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 69 | lead | J102143.31+264544.0 | 12.39 | 0.22 | 0.157 | 13.36 | Gaia match G=17.04, plx=2.13 mas; W2=12.39, W1-W2=0.22, mu=0.157+/-0.004"/yr, H_W2=13.36; http://byw.tools/wiseview#ra=155.43050&dec=26.76224&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 70 | lead | J102310.91+273415.5 | 12.71 | 0.21 | 0.133 | 13.33 | Gaia match G=18.52, plx=nan mas; W2=12.71, W1-W2=0.21, mu=0.133+/-0.006"/yr, H_W2=13.33; http://byw.tools/wiseview#ra=155.79546&dec=27.57099&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 73 | lead | J102657.65+340118.3 | 12.63 | 0.22 | 0.102 | 12.69 | Gaia match G=17.01, plx=nan mas; W2=12.63, W1-W2=0.22, mu=0.102+/-0.005"/yr, H_W2=12.69; http://byw.tools/wiseview#ra=156.74024&dec=34.02175&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
