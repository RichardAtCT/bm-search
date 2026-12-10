# v4 survey: frozen v4 over fresh sky (running summary)

Fields finished: 80 of 80 (7994 deg2). Code: frozen v4 (e9f6a73), unchanged. Leads are follow-up targets, not discoveries.

## Known L/T/Y dwarfs inside the limits

Recovered 721/895 = 81% (68% interval 79%-82%).

| W2 | recovered |
|---|---|
| (8.0, 13.0] | 98/130 |
| (13.0, 14.0] | 148/186 |
| (14.0, 14.5] | 127/141 |
| (14.5, 15.0] | 182/214 |
| (15.0, 15.5] | 165/223 |

Miss reasons:

- inside the halo: 40
- one of a: 32
- CatWISE motion S/N: 24
- artefact/contamination flag set: 22
- blended fit : 20
- W2 outside the: 10
- CatWISE motion below: 10
- no CatWISE2020 detection: 9
- Gaia match looks: 4
- W2 S/N below: 1
- W1-W2 0.09 <: 1
- W1-W2 0.06 <: 1

## Unknowns and leads

Unknowns 13511 (1.69 per deg2); leads 8722.

Lead verdicts (automatic vetting chain, tools/vet_survey_leads.py):

- galaxy: 3483
- not red: 2723
- side-detection: 1419
- faint: 940
- red, unconfirmed: 93
- candidate: 57
- strong candidate: 7

## Candidates (64; strong 7)

Red, point-like, on the CatWISE motion track in 2MASS or Pan-STARRS; strong = also Gaia DR4 parallax S/N >= 5 or Gaia motion agrees. All need a spectrum.

| field | lead | verdict | W2 | J-W2 | i-z | Gaia plx (mas) | dist (pc) | novelty |
|---|---|---|---|---|---|---|---|---|
| s65 | J143102.58+742901.5 | strong candidate | 13.77 | 2.23 | 1.38 | 20.7 | 48 | apparently new |
| s55 | J203936.95-562005.4 | strong candidate | 14.10 | 2.18 |  | 20.7 | 48 | apparently new |
| s49 | J084315.59+464031.1 | strong candidate | 13.86 | 2.13 | 1.56 | 19.6 | 51 | apparently new |
| s52 | J034314.81-283713.8 | strong candidate | 13.90 | 2.26 | 1.41 | 17.3 | 58 | listed candidate |
| s71 | J222807.66-565421.4 | strong candidate | 13.79 | 2.14 |  | 12.5 | 80 | listed candidate |
| s73 | J140106.78-241415.9 | strong candidate | 14.26 | 2.20 | 1.50 | 11.7 | 86 | apparently new |
| s39 | J030011.83-224051.8 | strong candidate | 14.26 | 2.08 | 1.46 | 10.7 | 93 | apparently new |
| s73 | J134856.52-271241.5 | candidate | 14.01 | 3.49 |  |  |  | apparently new |
| s78 | J025140.43-484718.6 | candidate | 13.55 | 2.74 |  |  |  | listed candidate |
| s51 | J014707.82-054847.8 | candidate | 13.95 | 2.73 |  |  |  | listed candidate |
| s57 | J010455.74-433630.6 | candidate | 14.70 | 2.70 |  |  |  | listed candidate |
| s63 | J012950.22-312949.3 | candidate | 14.79 | 2.69 |  |  |  | apparently new |
| s16 | J205042.25-463859.0 | candidate | 13.84 | 2.63 |  |  |  | listed candidate |
| s36 | J101503.49-081115.9 | candidate | 14.86 | 2.56 | 1.52 |  |  | apparently new |
| s51 | J021842.91-061356.7 | candidate | 14.48 | 2.55 | 1.45 |  |  | listed candidate |
| s58 | J135925.09-044643.8 | candidate | 14.19 | 2.51 | 1.56 |  |  | apparently new |
| s55 | J204552.99-542824.1 | candidate | 14.54 | 2.47 |  |  |  | listed candidate |
| s57 | J013104.03-454800.2 | candidate | 14.32 | 2.44 |  |  |  | listed candidate |
| s24 | J024936.98-363005.9 | candidate | 15.02 | 2.44 |  |  |  | apparently new |
| s57 | J012851.90-515929.7 | candidate | 14.20 | 2.44 |  |  |  | listed candidate |
| s09 | J020853.16-683105.9 | candidate | 14.25 | 2.42 |  |  |  | apparently new |
| s16 | J211239.94-441008.4 | candidate | 14.89 | 2.39 |  |  |  | listed candidate |
| s03 | J141936.60+404007.7 | candidate | 14.79 | 2.38 | 1.44 |  |  | apparently new |
| s30 | J093659.94+291106.6 | candidate | 14.41 | 2.38 | 1.35 |  |  | apparently new |
| s57 | J014000.55-483341.8 | candidate | 14.51 | 2.36 |  |  |  | listed candidate |
| s17 | J150537.18+281256.6 | candidate | 14.15 | 2.35 | 1.36 |  |  | apparently new |
| s79 | J130613.47+552942.3 | candidate | 14.73 | 2.34 | 1.39 |  |  | apparently new |
| s20 | J135117.05-101508.8 | candidate | 13.78 | 2.34 | 1.38 |  |  | apparently new |
| s57 | J005529.15-495025.3 | candidate | 14.19 | 2.34 |  |  |  | listed candidate |
| s47 | J233712.68-310721.4 | candidate | 15.02 | 2.33 |  |  |  | apparently new |
| s51 | J020108.49-113759.8 | candidate | 14.33 | 2.33 | 1.68 |  |  | listed candidate |
| s51 | J015816.41-041417.7 | candidate | 15.11 | 2.31 | 1.27 |  |  | listed candidate |
| s56 | J233155.89-621103.4 | candidate | 14.51 | 2.28 |  |  |  | listed candidate |
| s15 | J021807.75+211034.9 | candidate | 15.17 | 2.27 | 1.47 |  |  | apparently new |
| s80 | J211230.13-074009.1 | candidate | 14.90 | 2.24 | 1.35 |  |  | apparently new |
| s79 | J131754.46+560226.0 | candidate | 14.55 | 2.24 | 1.35 |  |  | apparently new |
| s71 | J224311.47-622018.5 | candidate | 14.49 | 2.24 |  |  |  | listed candidate |
| s41 | J104536.09-043210.8 | candidate | 14.53 | 2.24 | 1.54 |  |  | apparently new |
| s33 | J225114.84-175843.3 | candidate | 14.25 | 2.23 | 1.32 |  |  | apparently new |
| s69 | J230504.27-045616.4 | candidate | 14.90 | 2.21 | 0.18 |  |  | apparently new |
| s80 | J210051.97-100341.4 | candidate | 15.15 | 2.18 | 1.37 |  |  | apparently new |
| s74 | J225004.55-440854.3 | candidate | 14.30 | 2.17 |  |  |  | listed candidate |
| s16 | J203654.15-453027.8 | candidate | 14.47 | 2.17 |  |  |  | listed candidate |
| s43 | J114814.86+510209.9 | candidate | 14.80 | 2.16 | 1.41 |  |  | apparently new |
| s34 | J102505.11+575652.7 | candidate | 14.37 | 2.16 | 1.40 |  |  | apparently new |
| s24 | J031941.36-363602.5 | candidate | 14.68 | 2.15 |  |  |  | listed candidate |
| s74 | J222217.68-431330.5 | candidate | 14.76 | 2.15 |  |  |  | listed candidate |
| s29 | J221147.41-242957.7 | candidate | 14.97 | 2.13 | 1.34 |  |  | apparently new |
| s79 | J131001.08+545849.7 | candidate | 15.12 | 2.12 | 1.25 |  |  | apparently new |
| s12 | J142742.26-044849.8 | candidate | 14.74 | 2.12 | 1.52 |  |  | apparently new |
| s53 | J233616.74-083929.3 | candidate | 15.09 | 2.11 | 1.44 |  |  | apparently new |
| s32 | J025724.48-013450.8 | candidate | 14.34 | 2.10 | 1.42 |  |  | apparently new |
| s29 | J220809.28-214711.1 | candidate | 15.05 | 2.09 | 1.14 |  |  | apparently new |
| s71 | J221425.31-562726.3 | candidate | 14.95 | 2.06 |  |  |  | listed candidate |
| s14 | J145643.46+430130.5 | candidate | 14.23 | 2.06 | 1.50 |  |  | apparently new |
| s56 | J000234.49-591852.8 | candidate | 14.28 | 2.06 |  |  |  | apparently new |
| s16 | J210825.89-392922.2 | candidate | 14.33 | 2.04 |  |  |  | apparently new |
| s15 | J020529.44+190711.8 | candidate | 14.55 | 2.04 | 1.51 |  |  | apparently new |
| s14 | J150115.92+424957.7 | candidate | 14.62 | 2.03 | 1.44 |  |  | apparently new |
| s57 | J012107.94-445100.4 | candidate | 15.18 | 2.03 |  |  |  | listed candidate |
| s47 | J000645.83-312511.0 | candidate | 14.50 | 2.03 |  |  |  | apparently new |
| s58 | J141318.79-030502.0 | candidate | 15.22 | 2.03 | 1.47 |  |  | apparently new |
| s50 | J210538.89-291607.0 | candidate | 14.69 | 2.01 | 1.33 |  |  | apparently new |
| s13 | J035227.18-594631.9 | candidate | 14.66 | 2.01 |  |  |  | listed candidate |

## Per field

| field | ra_deg | dec_deg | area_deg2 | known_inside | recovered | unknowns | leads | candidates | strong |
|---|---|---|---|---|---|---|---|---|---|
| s01 | 176.0 | 42.0 | 99.923 | 18 | 17 | 124 | 72 | 0 | 0 |
| s02 | 180.0 | 6.0 | 99.923 | 17 | 14 | 149 | 91 | 0 | 0 |
| s03 | 208.0 | 42.0 | 99.923 | 16 | 14 | 197 | 138 | 1 | 0 |
| s04 | 235.636 | 24.0 | 99.923 | 16 | 14 | 115 | 72 | 0 | 0 |
| s05 | 216.0 | 60.0 | 99.923 | 15 | 14 | 77 | 39 | 0 | 0 |
| s06 | 42.7119 | -12.0 | 99.923 | 15 | 13 | 159 | 110 | 0 | 0 |
| s07 | 221.053 | -18.0 | 99.923 | 15 | 12 | 233 | 143 | 0 | 0 |
| s08 | 346.154 | -30.0 | 99.923 | 15 | 12 | 159 | 103 | 0 | 0 |
| s09 | 30.0 | -66.0 | 99.923 | 15 | 12 | 98 | 59 | 1 | 0 |
| s10 | 144.0 | 6.0 | 99.923 | 15 | 13 | 100 | 52 | 0 | 0 |
| s11 | 176.727 | 24.0 | 99.923 | 14 | 13 | 147 | 100 | 0 | 0 |
| s12 | 222.0 | -6.0 | 99.923 | 14 | 12 | 165 | 112 | 1 | 0 |
| s13 | 60.0 | -60.0 | 99.923 | 14 | 8 | 125 | 77 | 1 | 0 |
| s14 | 225.0 | 48.0 | 99.923 | 14 | 12 | 199 | 131 | 2 | 0 |
| s15 | 31.5789 | 18.0 | 99.923 | 14 | 11 | 193 | 142 | 2 | 0 |
| s16 | 312.0 | -42.0 | 99.923 | 14 | 12 | 145 | 87 | 4 | 0 |
| s17 | 221.538 | 30.0 | 99.923 | 14 | 12 | 126 | 75 | 1 | 0 |
| s18 | 192.0 | 42.0 | 99.923 | 14 | 11 | 113 | 55 | 0 | 0 |
| s19 | 246.316 | 18.0 | 99.923 | 13 | 11 | 84 | 57 | 0 | 0 |
| s20 | 207.458 | -12.0 | 99.923 | 13 | 9 | 187 | 125 | 1 | 0 |
| s21 | 138.947 | 18.0 | 99.923 | 13 | 7 | 90 | 46 | 0 | 0 |
| s22 | 257.143 | 54.0 | 99.923 | 13 | 11 | 109 | 63 | 0 | 0 |
| s23 | 198.0 | 0.0 | 99.923 | 13 | 8 | 508 | 349 | 0 | 0 |
| s24 | 44.0816 | -36.0 | 99.923 | 13 | 12 | 208 | 132 | 2 | 0 |
| s25 | 14.6939 | -36.0 | 99.923 | 13 | 11 | 115 | 70 | 0 | 0 |
| s26 | 180.0 | 66.0 | 99.923 | 13 | 11 | 87 | 53 | 0 | 0 |
| s27 | 255.0 | 66.0 | 99.923 | 13 | 10 | 521 | 371 | 0 | 0 |
| s28 | 152.0 | 42.0 | 99.923 | 13 | 9 | 101 | 64 | 0 | 0 |
| s29 | 333.818 | -24.0 | 99.923 | 12 | 11 | 164 | 101 | 2 | 0 |
| s30 | 138.462 | 30.0 | 99.923 | 12 | 9 | 88 | 42 | 1 | 0 |
| s31 | 12.0 | 0.0 | 99.923 | 12 | 11 | 174 | 105 | 0 | 0 |
| s32 | 42.0 | 0.0 | 99.923 | 12 | 10 | 151 | 97 | 1 | 0 |
| s33 | 347.368 | -18.0 | 99.923 | 12 | 8 | 148 | 101 | 1 | 0 |
| s34 | 154.286 | 54.0 | 99.923 | 12 | 7 | 88 | 51 | 1 | 0 |
| s35 | 151.579 | 18.0 | 99.923 | 12 | 12 | 127 | 66 | 0 | 0 |
| s36 | 150.0 | -6.0 | 99.923 | 12 | 11 | 126 | 77 | 1 | 0 |
| s37 | 195.789 | -18.0 | 99.923 | 12 | 10 | 446 | 304 | 0 | 0 |
| s38 | 202.105 | 18.0 | 99.923 | 12 | 10 | 476 | 337 | 0 | 0 |
| s39 | 39.2727 | -24.0 | 99.923 | 12 | 10 | 284 | 196 | 1 | 1 |
| s40 | 132.0 | 60.0 | 99.923 | 11 | 9 | 83 | 51 | 0 | 0 |
| s41 | 162.0 | 0.0 | 99.923 | 11 | 9 | 129 | 80 | 1 | 0 |
| s42 | 249.796 | 36.0 | 99.923 | 11 | 9 | 86 | 45 | 0 | 0 |
| s43 | 174.857 | 54.0 | 99.923 | 11 | 8 | 128 | 75 | 1 | 0 |
| s44 | 61.0169 | -12.0 | 99.923 | 11 | 8 | 82 | 52 | 0 | 0 |
| s45 | 65.4545 | -24.0 | 99.923 | 11 | 7 | 89 | 56 | 0 | 0 |
| s46 | 0.0 | -78.0 | 99.923 | 10 | 7 | 156 | 96 | 0 | 0 |
| s47 | 0.0 | -30.0 | 99.923 | 10 | 9 | 154 | 82 | 2 | 0 |
| s48 | 64.0 | -42.0 | 99.923 | 10 | 6 | 89 | 54 | 0 | 0 |
| s49 | 135.0 | 48.0 | 99.923 | 10 | 8 | 108 | 57 | 1 | 1 |
| s50 | 314.182 | -24.0 | 99.923 | 10 | 8 | 132 | 92 | 1 | 0 |
| s51 | 30.0 | -6.0 | 99.923 | 10 | 9 | 407 | 296 | 4 | 0 |
| s52 | 52.3636 | -24.0 | 99.923 | 10 | 9 | 147 | 97 | 1 | 1 |
| s53 | 354.0 | -6.0 | 99.923 | 10 | 9 | 169 | 108 | 1 | 0 |
| s54 | 330.0 | -6.0 | 99.923 | 10 | 9 | 150 | 98 | 0 | 0 |
| s55 | 312.0 | -60.0 | 99.923 | 10 | 7 | 169 | 103 | 2 | 1 |
| s56 | 0.0 | -60.0 | 99.923 | 9 | 8 | 128 | 68 | 2 | 0 |
| s57 | 18.0 | -48.0 | 99.923 | 9 | 7 | 136 | 96 | 6 | 0 |
| s58 | 210.0 | 0.0 | 99.923 | 9 | 8 | 169 | 108 | 2 | 0 |
| s59 | 193.846 | 30.0 | 99.923 | 9 | 8 | 134 | 64 | 0 | 0 |
| s60 | 207.692 | 30.0 | 99.923 | 10 | 8 | 365 | 256 | 0 | 0 |
| s61 | 25.2632 | -18.0 | 99.923 | 9 | 8 | 210 | 144 | 0 | 0 |
| s62 | 183.273 | -24.0 | 99.923 | 9 | 8 | 589 | 408 | 0 | 0 |
| s63 | 27.6923 | -30.0 | 99.923 | 9 | 5 | 131 | 89 | 1 | 0 |
| s64 | 351.0 | -48.0 | 99.923 | 9 | 6 | 133 | 88 | 0 | 0 |
| s65 | 227.368 | 72.0 | 99.923 | 9 | 5 | 80 | 48 | 1 | 1 |
| s66 | 180.0 | 78.0 | 99.923 | 8 | 7 | 81 | 42 | 0 | 0 |
| s67 | 335.593 | 12.0 | 99.923 | 8 | 7 | 97 | 61 | 0 | 0 |
| s68 | 42.7119 | 12.0 | 99.923 | 8 | 7 | 211 | 144 | 0 | 0 |
| s69 | 342.0 | -6.0 | 99.923 | 8 | 7 | 151 | 94 | 1 | 0 |
| s70 | 234.0 | 0.0 | 99.923 | 8 | 7 | 141 | 92 | 0 | 0 |
| s71 | 336.0 | -60.0 | 99.923 | 8 | 6 | 152 | 91 | 3 | 1 |
| s72 | 24.0 | 6.0 | 99.923 | 8 | 4 | 338 | 242 | 0 | 0 |
| s73 | 209.455 | -24.0 | 99.923 | 8 | 8 | 221 | 143 | 2 | 1 |
| s74 | 336.0 | -42.0 | 99.923 | 7 | 4 | 140 | 86 | 2 | 0 |
| s75 | 235.102 | 36.0 | 99.923 | 7 | 6 | 111 | 61 | 0 | 0 |
| s76 | 189.474 | 18.0 | 99.923 | 7 | 5 | 135 | 84 | 0 | 0 |
| s77 | 0.0 | 24.0 | 99.923 | 7 | 7 | 114 | 69 | 0 | 0 |
| s78 | 36.0 | -48.0 | 99.923 | 6 | 4 | 121 | 88 | 1 | 0 |
| s79 | 195.429 | 54.0 | 99.923 | 5 | 4 | 101 | 58 | 3 | 0 |
| s80 | 317.288 | -12.0 | 99.923 | 4 | 2 | 138 | 91 | 2 | 0 |

## Reading the result (written after the run; does not change any cut)

- Completeness on 80 fresh fields, 895 known L/T/Y inside the limits: 81% (79-82%), close to the
  84% on the three v4 held-out fields. It is lowest for the brightest objects (W2 < 13: 75%), where
  bright-star halos and blends dominate the misses, and for W2 15-15.5 (74%).
- 8,722 leads (1.1 per deg2). The automatic chain sets aside 3,483 galaxies, 1,419 side-detections
  of brighter stars, 2,723 with non-L/T colours and 940 too faint for 2MASS/Pan-STARRS.
- 64 leads are red, point-like and on their CatWISE motion track in 2MASS or Pan-STARRS
  (57 candidates, 7 strong). Some are already in published candidate lists (Carnero Rosell+2019
  DES), which is a useful check that the chain picks the right kind of object.
- The 7 strong candidates have Gaia DR4 parallaxes of 10.7-20.7 mas (48-93 pc). The three nearest,
  J143102.58+742901.5, J203936.95-562005.4 and J084315.59+464031.1, have M_G 17.3-17.7, the
  absolute magnitude of early-L dwarfs, and are in no list we checked, including SIMBAD. In Gaia
  DR3 they had no parallax, so they are absent from Gaia's DR3 ultracool samples. All need a
  near-infrared spectrum; they remain leads.
- Archive notes: the Gaia archive aborts jobs over 60 s, so two fields near the Magellanic Clouds
  (s13, s46) were fetched in dec strips (tools/gaia_split_fill.py, same rows); other failures were
  network drops, retried.
