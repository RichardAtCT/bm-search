# Result: deep DR11 matched-filter stream search (frozen run, 2026-12-20)

**Null result.** Over 12,310 deg² of held-out Legacy Surveys DR11 south sky (|b| > 30°, DM 16–18.5, 16–50 kpc),
no unknown on-isochrone stream segment passes the frozen threshold (Z ≥ 9.42, set from colour controls before
the search so that ~3 false candidates were expected) together with the contrast veto. The five groups above
threshold are all known: Pal 5 and its tails (three groups, one also overlapping the Serpens-24 track),
300S/Gaia-10 (Sagittarius zone) and Tri-Pis. The development region (2,000 deg²) also gave no unknown group.

| Item | Result |
|---|---|
| Held-out area | 12,310 deg², 95 patches, 6 distance moduli |
| Threshold | Z_thr = 9.42 (control filters, committed before the on-isochrone run) |
| Unknown on-groups above Z_thr with contrast ≥ 2 | **0** (expected false ≈ 3) |
| Unknown groups at Z ≥ 7 (no veto) | on-isochrone 34 vs 117 in the two control filters (≈ 58 each): no excess population |
| Known structures recovered (held-out) | Pal 5, 300S/Gaia-10, Tri-Pis; 4 distinct structures of 48 tracks in footprint |
| Known recovered (development) | ATLAS-Aliqa Uma, Tucana III, Phoenix, Murrumbidgee/Orinoco, New-25 |
| Completeness (400 injections) | 0.43–0.82 at μ_V 32–33, 0.04–0.09 at 33–34, ≤ 0.04 fainter; 50% near μ_V ≈ 33 |

What this means: DR11's photometry alone, with its ±5–10% survey patterns, reaches streams down to about
μ_V ≈ 33 mag arcsec⁻² at 20–50 kpc. Within that limit there are no unknown streams in this footprint. All 10 Euclid
DR1 candidates, all Wayfinding candidates and most galstreams entries are fainter than this and were not recovered,
as expected from the injections.

## Serpens-24 and CorBor-Serpens (targeted tests)

Predicted (before looking) from the published Gaia giant excesses: ≥ 857 ± 192 extra selected stars along
Serpens-24 (≥ 24 per degree), ≥ 176 ± 93 along CorBor-Serpens (≥ 4.8 per degree).

| Stream | Preregistered fit (±8°, quadratic) | Controls (red1 / red2) | Local fit (±3°) |
|---|---|---|---|
| Serpens-24 (σ 0.8°) | A = 127 ± 15 /deg, Z = 8.4 | 50 ± 14 (3.5σ) / 44 ± 13 (3.5σ) | −5 ± 30 /deg |
| CorBor-Serpens (σ 0.49°) | A = 30 ± 9 /deg, Z = 3.3 | 25 ± 10 (2.6σ) / −11 ± 9 | 28 ± 13 /deg (controls 31, 34) |

Both are **inconclusive**. Serpens-24's preregistered fit is significant, but the field density falls by a factor of
two across ±8° (the track runs toward the inner Galaxy), the colour controls also give 3.5σ, and the excess vanishes
when the fit is restricted to ±3° (where the uncertainty, 30 stars/deg, is larger than the prediction). The
matched-filter search itself does not detect Serpens-24 apart from where Pal 5's trailing tail crosses it. For
CorBor-Serpens the on-isochrone excess equals the control excess (a shared feature), and the predicted signal
(≈ 5 stars/deg) is below DR11's sensitivity (≈ 10 stars/deg, 1σ). Neither result supports nor refutes the streams.

Files: `heldout_on_groups.csv`, `heldout_control_groups.csv`, `*_known_recovery.csv`, `inj_dev_v3.csv`,
`heldout_ctrl_threshold.json`, `Serpens-24_*.json`, `CorBor-Serpens_*.json`, `serpens24_profile.png`.
Post-freeze changes: `../CHANGELOG.md` (one bug fix in the track test).
