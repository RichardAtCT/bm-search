# v4 held-out result (frozen at e9f6a73, each field run once)

Fields: test7 (RA 225.763, Dec +12), test8 (164.211, -18), test9 (183.051, -12), 100 deg² each.

| field | found inside limits | false positives per deg² | unlisted leads |
|---|---|---|---|
| test7 | 12/15 | 0.18 | 92 |
| test8 | 15/15 | 0.35 | 98 |
| test9 | 11/15 | 0.45 | 129 |
| **all** | **38/45 = 84% (68% interval 78-89%)** | **0.33** | **319** |

Recovery by brightness (pooled):

| W2 range | found | fraction | 68% interval |
|---|---|---|---|
| all | 38/45 | 84% | 78%-89% |
| W2 8-13 | 6/7 | 86% | 68%-94% |
| W2 13-14 | 5/5 | 100% | 83%-100% |
| W2 14-14.5 | 9/11 | 82% | 68%-91% |
| W2 14.5-15 | 10/12 | 83% | 70%-91% |
| W2 15-15.5 | 8/10 | 80% | 65%-90% |

Comparison: frozen v3 on its six held-out fields (test, test2, test3, test4, test5, test6)
found 47/65 = 72%. v4 is about 12 points higher, and its recovery no longer drops for the
faintest objects (W2 15-15.5: 8/10). The price is more false alarms: 0.33 per deg² against
0.06-0.28 for v3, mostly image artefacts and bad astrometry let through by the unTimely rescue.

Misses inside limits (7):
- test7 T7 SDSS J150411.63+102718.4: CatWISE artefact flag (ab_flags).
- test7 T4 ULAS J150547.89+070316.6: CatWISE motion S/N 2.1, below the download pre-filter.
- test7 L4 2MASSW J1506544+132106: inside a bright Gaia star's halo (W2 10.9, 1.07"/yr).
- test9 L4 pec SIMP J12184982-1332525: inside a bright Gaia star's halo.
- test9 L4.5 J120832.53-081820.0: motion just under 0.1"/yr.
- test9 L9 J121656.87-153931.5 and L5 J121712.39-153147.9: two real L dwarfs 8' apart removed
  together by the chain cut (meant for solar-system trails). The chain cut needs a rethink.

Unlisted survivors are leads, not discoveries.
