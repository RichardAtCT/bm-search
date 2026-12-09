# Pre-registration version 4: DRAFT, NOT FROZEN

Waiting for Richard's approval. When approved: copy into prereg/thresholds.md with the
STATUS: FROZEN marker and the `make freeze-hashes` lines, commit, then run each test
field once.

Cuts: as config/pipeline.yaml at the latest commit touching this file (v3 plus Gaia DR4,
unTimely W1+W2 motion rescue at S/N >= 5, companion channel, motion S/N >= 8, AllWISE
halo flags clean, fast movers (>= 0.5"/yr) allowed nb = 3).

Trained on seven fields (dev, test, test2, test3, test4, test5, test6; 114 known L/T/Y
inside limits): 102/114 = 89.5%, 1.49 unknown survivors per deg².

Held-out fields, never queried, chosen by the same rule as test2/test3 (richest unused
grid fields with |b| > 30 deg, |ecliptic latitude| 9-29 deg, no overlap with any used
or reserved field, including test4-test6), from the list the other thread left for v4:

| role | RA (deg) | Dec (deg) | radius (deg) |
|---|---|---|---|
| test7 | 225.763 | +12 | 5.642 |
| test8 | 164.211 | -18 | 5.642 |
| test9 | 183.051 | -12 | 5.642 |

Reported result: recovery of known L/T/Y inside the limits (W2 8.0-15.5, motion
>= 0.1"/yr) as a function of W2 brightness, with 68% intervals, over the three fields
together, plus false positives per deg². Richard noted the 80% target is arbitrary;
recovery is reported against brightness rather than as a single pass/fail.
