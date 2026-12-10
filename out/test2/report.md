# Field `test2` (test)

Centre RA 213.559322, Dec 12.0, radius 5.642 deg (99.9 deg²). Code version `ffe1513370`.

## Recovery

- Known L/T/Y dwarfs in field: **31**; inside the limits (W2 ≤ 15.5, μ ≥ 0.1″/yr): **19**.
- Recovered inside limits: **14/19** = **74%** (68% interval 63–82%; target 80%).
- Recovered of all known in field (raw): 14/31.

![recovery vs W2](recovery_by_w2.png) ![recovery vs motion](recovery_by_pm.png)

## Survivors and false positives

- Pre-filtered CatWISE sources: 223525; survivors of all cuts: 85 (16 known, 69 not in the reference lists).
- Labelled false positives: 6 = **0.060 per deg²** (upper bound if every unknown is false: 0.691 per deg²).
- Labels: {'lead': 36, 'known in SIMBAD': 17, 'check': 10, 'image artefact': 5, 'bad astrometry': 1} (0 confirmed by eye; the rest are automatic proposals).

![reduced proper motion diagram](rpm_diagram.png)

## Misses inside the limits

| object | SpT | W2 | μ (″/yr) | reason |
|---|---|---|---|---|
| SDSS J141011.14+132900.8 | L4 | 15.04 | 0.138 | W1-W2 bluer than the cut |
| ULAS J141756.22+133045.8 | T5 | 14.83 | 0.131 | CatWISE motion S/N below the cut |
| SDSS J142257.15+082752.1 | L2.1 | 13.02 | 0.600 | inside the halo of a bright Gaia star |
| GD 165B | L3:: | 13.33 | 0.261 | inside the halo of a bright Gaia star |
| J142913.90+124730.7 | L8.5 | 15.45 | 0.107 | CatWISE motion below the cut |

Full list including objects outside the limits: `misses.csv`.

## Unlisted candidates (leads, not discoveries)

Label `lead`: nothing in the reference lists, SIMBAD or Gaia. Label `check`: ambiguous (for example a SIMBAD high-motion star with no spectral type). Both need the eye check.

| rank | label | CatWISE name | W2 | W1−W2 | μ (″/yr) | H_W2 | note |
|---|---|---|---|---|---|---|---|
| 1 | lead | J141930.47+103034.2 | 15.40 | 0.23 | 0.775 | 19.85 | no Gaia DR3 counterpart; W2=15.40, W1-W2=0.23, mu=0.775+/-0.022"/yr, H_W2=19.85; http://byw.tools/wiseview#ra=214.87651&dec=10.50943&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 4 | lead | J141150.38+074210.0 | 15.14 | 0.58 | 0.655 | 19.22 | no Gaia DR3 counterpart; W2=15.14, W1-W2=0.58, mu=0.655+/-0.019"/yr, H_W2=19.22; http://byw.tools/wiseview#ra=212.96003&dec=7.70279&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 5 | check | J142014.31+095628.8 | 15.30 | 0.27 | 0.429 | 18.46 | SIMBAD Gaia DR3 1177009472204789248 (PM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=215.05972&dec=9.94142&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 7 | lead | J140005.46+134329.6 | 15.48 | 0.71 | 0.332 | 18.09 | SIMBAD SDSS J140005.07+134334.5 (Sy1, SpT -) (non-stellar type, check); no Gaia DR3 counterpart; W2=15.48, W1-W2=0.71, mu=0.332+/-0.030"/yr, H_W2=18.09; http://byw.tools/wiseview#ra=210.02284&dec=13.72487&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 10 | lead | J142234.61+132139.9 | 15.03 | 0.38 | 0.279 | 17.26 | no Gaia DR3 counterpart; W2=15.03, W1-W2=0.38, mu=0.279+/-0.020"/yr, H_W2=17.26; http://byw.tools/wiseview#ra=215.64419&dec=13.36109&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 11 | lead | J135239.40+102509.0 | 15.35 | 0.25 | 0.236 | 17.21 | no Gaia DR3 counterpart; W2=15.35, W1-W2=0.25, mu=0.236+/-0.021"/yr, H_W2=17.21; http://byw.tools/wiseview#ra=208.16417&dec=10.41913&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 12 | lead | J142149.87+091110.5 | 14.90 | 0.36 | 0.283 | 17.16 | no Gaia DR3 counterpart; W2=14.90, W1-W2=0.36, mu=0.283+/-0.023"/yr, H_W2=17.16; http://byw.tools/wiseview#ra=215.45787&dec=9.18632&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 17 | lead | J142423.28+134759.9 | 14.90 | 0.18 | 0.235 | 16.76 | SIMBAD LEDA   86470 (AG?, SpT -) (non-stellar type, check); no Gaia DR3 counterpart; W2=14.90, W1-W2=0.18, mu=0.235+/-0.017"/yr, H_W2=16.76; http://byw.tools/wiseview#ra=216.09696&dec=13.80001&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 18 | lead | J140520.21+102441.8 | 15.40 | 0.37 | 0.182 | 16.71 | SIMBAD LEDA 4539809 (G, SpT -) (non-stellar type, check); no Gaia DR3 counterpart; W2=15.40, W1-W2=0.37, mu=0.182+/-0.019"/yr, H_W2=16.71; http://byw.tools/wiseview#ra=211.33422&dec=10.41163&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 19 | lead | J143035.88+145606.8 | 14.87 | 0.23 | 0.233 | 16.71 | no Gaia DR3 counterpart; W2=14.87, W1-W2=0.23, mu=0.233+/-0.014"/yr, H_W2=16.71; http://byw.tools/wiseview#ra=217.64950&dec=14.93523&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 20 | lead | J140707.37+075705.8 | 15.38 | 0.35 | 0.184 | 16.71 | SIMBAD SDSS J140707.25+075704.3 (G, SpT -) (non-stellar type, check); no Gaia DR3 counterpart; W2=15.38, W1-W2=0.35, mu=0.184+/-0.022"/yr, H_W2=16.71; http://byw.tools/wiseview#ra=211.78071&dec=7.95161&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 22 | lead | J143327.65+092806.9 | 14.87 | 1.11 | 0.230 | 16.68 | no Gaia DR3 counterpart; W2=14.87, W1-W2=1.11, mu=0.230+/-0.019"/yr, H_W2=16.68; http://byw.tools/wiseview#ra=218.36522&dec=9.46860&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 23 | check | J140415.17+165718.2 | 15.35 | 0.18 | 0.184 | 16.68 | Gaia 1233235090940414336 at 1.91" has motion 0.009"/yr vs CatWISE 0.184"/yr (possibly an unrelated neighbour); http://byw.tools/wiseview#ra=211.06317&dec=16.95511&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 24 | lead | J140211.67+092431.7 | 14.11 | 0.24 | 0.325 | 16.67 | SIMBAD SDSS J140211.80+092429.4 (G, SpT -) (non-stellar type, check); no Gaia DR3 counterpart; W2=14.11, W1-W2=0.24, mu=0.325+/-0.009"/yr, H_W2=16.67; http://byw.tools/wiseview#ra=210.54862&dec=9.40889&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 25 | lead | J141838.95+090207.2 | 15.24 | 0.25 | 0.192 | 16.66 | Gaia match G=20.28, plx=3.50 mas; W2=15.24, W1-W2=0.25, mu=0.192+/-0.023"/yr, H_W2=16.66; http://byw.tools/wiseview#ra=214.66229&dec=9.03536&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 26 | lead | J141927.39+085148.4 | 15.28 | 0.19 | 0.177 | 16.52 | Gaia match G=20.52, plx=4.81 mas; W2=15.28, W1-W2=0.19, mu=0.177+/-0.018"/yr, H_W2=16.52; http://byw.tools/wiseview#ra=214.86410&dec=8.86347&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 28 | lead | J141116.05+063140.9 | 15.41 | 0.17 | 0.158 | 16.40 | no Gaia DR3 counterpart; W2=15.41, W1-W2=0.17, mu=0.158+/-0.017"/yr, H_W2=16.40; http://byw.tools/wiseview#ra=212.81688&dec=6.52802&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 29 | lead | J140406.53+154433.7 | 15.27 | 0.18 | 0.165 | 16.35 | no Gaia DR3 counterpart; W2=15.27, W1-W2=0.18, mu=0.165+/-0.015"/yr, H_W2=16.35; http://byw.tools/wiseview#ra=211.02719&dec=15.74271&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 30 | lead | J141004.58+100948.2 | 15.10 | 0.17 | 0.173 | 16.29 | no Gaia DR3 counterpart; W2=15.10, W1-W2=0.17, mu=0.173+/-0.019"/yr, H_W2=16.29; http://byw.tools/wiseview#ra=212.51911&dec=10.16340&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 31 | lead | J135750.33+105057.2 | 15.39 | 0.17 | 0.144 | 16.19 | Gaia match G=20.58, plx=7.47 mas; W2=15.39, W1-W2=0.18, mu=0.144+/-0.017"/yr, H_W2=16.19; http://byw.tools/wiseview#ra=209.45969&dec=10.84923&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 33 | check | J141357.33+074913.8 | 14.25 | 0.20 | 0.217 | 15.94 | SIMBAD 2MASS J14135722+0749163 (PM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=213.48891&dec=7.82049&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 34 | check | J140125.77+143011.2 | 13.95 | 0.24 | 0.248 | 15.92 | SIMBAD Gaia DR3 1230807545359209984 (PM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=210.35735&dec=14.50313&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 35 | lead | J141720.93+173517.9 | 15.00 | 0.17 | 0.148 | 15.85 | SIMBAD LEDA 1536450 (G, SpT -) (non-stellar type, check); no Gaia DR3 counterpart; W2=15.00, W1-W2=0.18, mu=0.148+/-0.017"/yr, H_W2=15.85; http://byw.tools/wiseview#ra=214.33721&dec=17.58836&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 37 | lead | J142424.14+100824.0 | 15.14 | 0.17 | 0.137 | 15.83 | Gaia match G=20.70, plx=7.26 mas; W2=15.14, W1-W2=0.17, mu=0.137+/-0.015"/yr, H_W2=15.83; http://byw.tools/wiseview#ra=216.10059&dec=10.14002&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 38 | lead | J140244.37+155953.1 | 14.52 | 0.51 | 0.183 | 15.83 | SIMBAD USNO-A2.0 1050-07073423 (G, SpT -) (non-stellar type, check); Gaia match G=21.43, plx=nan mas; W2=14.52, W1-W2=0.51, mu=0.183+/-0.018"/yr, H_W2=15.83; http://byw.tools/wiseview#ra=210.68488&dec=15.99808&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 41 | lead | J135612.03+152220.3 | 14.93 | 0.16 | 0.147 | 15.76 | SIMBAD LEDA 3816231 (G, SpT -) (non-stellar type, check); no Gaia DR3 counterpart; W2=14.93, W1-W2=0.16, mu=0.147+/-0.018"/yr, H_W2=15.76; http://byw.tools/wiseview#ra=209.05024&dec=15.37236&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 44 | lead | J142803.56+095545.7 | 14.58 | 0.85 | 0.162 | 15.63 | SIMBAD 2MASS J14280376+0955432 (Sy2, SpT -) (non-stellar type, check); no Gaia DR3 counterpart; W2=14.58, W1-W2=0.85, mu=0.162+/-0.016"/yr, H_W2=15.63; http://byw.tools/wiseview#ra=217.01483&dec=9.92939&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 46 | lead | J140537.91+085910.6 | 14.60 | 0.19 | 0.144 | 15.40 | no Gaia DR3 counterpart; W2=14.60, W1-W2=0.19, mu=0.144+/-0.015"/yr, H_W2=15.40; http://byw.tools/wiseview#ra=211.40797&dec=8.98632&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 47 | lead | J140822.65+072706.6 | 14.80 | 0.27 | 0.131 | 15.39 | SIMBAD LEDA 1322106 (G, SpT -) (non-stellar type, check); no Gaia DR3 counterpart; W2=14.80, W1-W2=0.27, mu=0.131+/-0.014"/yr, H_W2=15.39; http://byw.tools/wiseview#ra=212.09439&dec=7.45184&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 48 | check | J140717.86+092633.1 | 13.62 | 0.23 | 0.222 | 15.35 | SIMBAD LSPM J1407+0926 (PM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=211.82443&dec=9.44256&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 50 | check | J142812.71+092846.5 | 14.48 | 0.32 | 0.145 | 15.28 | Gaia 1176363436109213696 at 2.17" has motion 0.019"/yr vs CatWISE 0.145"/yr (possibly an unrelated neighbour); http://byw.tools/wiseview#ra=217.05294&dec=9.47959&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 51 | check | J135649.19+153837.9 | 13.61 | 0.22 | 0.215 | 15.27 | SIMBAD Gaia DR3 1243176948092575872 (PM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=209.20497&dec=15.64385&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 56 | lead | J140359.84+074852.3 | 14.41 | 0.21 | 0.123 | 14.86 | Gaia match G=18.67, plx=nan mas; W2=14.41, W1-W2=0.21, mu=0.123+/-0.010"/yr, H_W2=14.86; http://byw.tools/wiseview#ra=210.99932&dec=7.81454&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 57 | lead | J143559.31+124038.0 | 14.75 | 0.25 | 0.105 | 14.85 | Gaia match G=20.93, plx=nan mas; W2=14.75, W1-W2=0.25, mu=0.105+/-0.012"/yr, H_W2=14.85; http://byw.tools/wiseview#ra=218.99711&dec=12.67723&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 67 | check | J135800.57+132837.5 | 12.33 | 0.23 | 0.288 | 14.62 | SIMBAD 2MASS J13580060+1328416 (LM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=209.50240&dec=13.47706&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 68 | lead | J142416.54+092534.5 | 14.37 | 0.32 | 0.111 | 14.60 | SIMBAD SDSS J142416.40+092530.1 (G, SpT -) (non-stellar type, check); no Gaia DR3 counterpart; W2=14.37, W1-W2=0.32, mu=0.111+/-0.011"/yr, H_W2=14.60; http://byw.tools/wiseview#ra=216.06889&dec=9.42628&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 69 | lead | J140303.53+103135.3 | 13.37 | 0.15 | 0.176 | 14.59 | Gaia match G=nan, plx=5.61 mas; W2=13.36, W1-W2=0.15, mu=0.176+/-0.006"/yr, H_W2=14.59; http://byw.tools/wiseview#ra=210.76471&dec=10.52649&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 71 | check | J135513.33+140617.6 | 13.86 | 0.20 | 0.126 | 14.36 | SIMBAD Gaia DR3 1230898014550307200 (PM*, SpT -) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=208.80553&dec=14.10491&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 73 | lead | J141846.93+113330.1 | 13.48 | 0.23 | 0.124 | 13.95 | SIMBAD LEDA 1395423 (G, SpT -) (non-stellar type, check); no Gaia DR3 counterpart; W2=13.48, W1-W2=0.23, mu=0.124+/-0.006"/yr, H_W2=13.95; http://byw.tools/wiseview#ra=214.69556&dec=11.55837&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 74 | lead | J142631.64+080702.0 | 13.85 | 0.16 | 0.103 | 13.90 | Gaia match G=18.65, plx=nan mas; W2=13.85, W1-W2=0.16, mu=0.103+/-0.007"/yr, H_W2=13.90; http://byw.tools/wiseview#ra=216.63185&dec=8.11724&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 76 | lead | J135525.28+090104.8 | 13.43 | 0.16 | 0.104 | 13.51 | Gaia match G=17.28, plx=nan mas; W2=13.43, W1-W2=0.16, mu=0.104+/-0.007"/yr, H_W2=13.51; http://byw.tools/wiseview#ra=208.85534&dec=9.01800&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 78 | lead | J135339.72+134048.0 | 13.01 | 0.16 | 0.106 | 13.14 | Gaia match G=17.35, plx=nan mas; W2=13.01, W1-W2=0.16, mu=0.106+/-0.005"/yr, H_W2=13.14; http://byw.tools/wiseview#ra=208.41550&dec=13.68000&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 79 | lead | J142224.94+103650.3 | 12.75 | 0.22 | 0.108 | 12.92 | Gaia match G=17.07, plx=nan mas; W2=12.75, W1-W2=0.22, mu=0.108+/-0.007"/yr, H_W2=12.92; http://byw.tools/wiseview#ra=215.60394&dec=10.61399&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 82 | check | J142316.65+131810.1 | 10.25 | 0.23 | 0.210 | 11.86 | SIMBAD LSPM J1423+1318 (LM*, SpT dM7) (star with no or late SpT in SIMBAD; may still be ultracool); http://byw.tools/wiseview#ra=215.81936&dec=13.30282&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 84 | lead | J140510.05+120608.8 | 11.08 | 0.17 | 0.121 | 11.49 | Gaia match G=15.50, plx=nan mas; W2=11.08, W1-W2=0.17, mu=0.121+/-0.004"/yr, H_W2=11.49; http://byw.tools/wiseview#ra=211.29189&dec=12.10245&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
| 85 | lead | J140928.59+092903.5 | 11.11 | 0.16 | 0.102 | 11.15 | Gaia match G=15.56, plx=nan mas; W2=11.11, W1-W2=0.16, mu=0.102+/-0.004"/yr, H_W2=11.15; http://byw.tools/wiseview#ra=212.36914&dec=9.48431&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false |
