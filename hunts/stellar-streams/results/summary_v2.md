# Result: v2 deeper DR11 stream search (weighted matched filter + Gaia DR4 cleaning), frozen run 2026-12-21

**Null result outside the Sagittarius zone.** Rules: [`prereg/search_rules_v2.md`](../prereg/search_rules_v2.md), frozen
2026-12-21 06:34Z with Richard's approval. Threshold Z_thr = 7.19 was set from the held-out colour controls and
committed (f147203) before the on-isochrone held-out run.

| Item | Result |
|---|---|
| Held-out area | 12,310 deg² (|b| > 30°, same sky as v1), 95 patches, DM 16–18.5 (16–50 kpc) |
| Threshold | Z_thr = 7.19 (≤ 3 expected false on-isochrone groups) |
| Unknown on-groups ≥ Z_thr with contrast ≥ 2, outside the Sgr zone | **0** |
| Unknown on-groups ≥ Z_thr in the Sgr zone (reported separately) | 3, all 1.6–4° from the Sagittarius track at a similar distance: (234.1, −15.1) and (232.1, −15.3), one structure at DM 17.5–18, Sgr leading arm there at DM ≈ 18.4; (40.1, +5.6) at DM 16.5–18.5, Sgr trailing arm at DM ≈ 17.3. Most likely Sagittarius debris, not new streams. |
| Population check, unknown groups outside Sgr zone | Z ≥ 6: 10 on-isochrone vs 12 expected from controls; Z ≥ 6.5: 6 vs 5.5; Z ≥ 7: 1 vs 3.5. No excess. |
| Known recovered (held-out) | Pal 5 (Z 19.2), Sagittarius (8.1). 300S/Gaia-10 (Z 9.4) and Tri-Pis (8.3) pass Z_thr but fail the contrast veto (red controls 8.3 and 9.6). v1 recovered Pal 5, 300S/Gaia-10 and Tri-Pis. |
| Known recovered (development) | 7 of 17 (v1 statistic on the same data: 5) |
| Wayfinding / Euclid DR1 candidates in footprint | none recovered (best Z 4.6–5.8); all are fainter than the reach below |
| Injection completeness (dev, frozen settings, veto at the injection's DM) | 50% near μ_V ≈ 34.0 mag arcsec⁻²: 100/98/94/89% at 31.5–33.5, 56% at 33.5–34, 25% at 34–34.5. v1 statistic on the same 400 streams: 50% near 32.3. |
| Injection completeness (veto over all DMs, as the evaluation applies it) | Unchanged: 100/97/92/84% at 31.5–33.5, 56% at 33.5–34, 24% at 34–34.5 (300 streams, `inj_dev_w_allctrl.csv`; post-freeze diagnostic) |

## Serpens-24 and CorBor-Serpens (preregistered readout)

| Track | Best v2 on-group matching the track | Reading |
|---|---|---|
| Serpens-24 | Z 15.0, but that group is Pal 5 (contrast 1.9, red control 13.2). Away from Pal 5: Z 5.4 at DM 16.5 (control 4.3) | Not detected apart from where Pal 5 crosses it, as in v1 |
| CorBor-Serpens | Z 5.35 (control 4.85) | Not detected |

Neither result refutes the streams: both predicted signals are near or below the depth where real streams in this
footprint are recovered.

## What changed from v1, and what it bought

On development sky the weighted filter with Gaia DR4 cleaning reaches about 1.7 mag arcsec⁻² fainter than v1's hard
cuts on the same data and recovers Elqui (50 kpc), Phoenix and Ravi ext. that v1 missed. On held-out sky it found no
unknown stream outside Sagittarius. The contrast veto is now the main cost: a real stream also lights up the red
control filters, which removed 300S/Gaia-10 and Tri-Pis. The all-DM veto diagnostic shows this does not happen for
injected streams that match the filter's isochrone ([Fe/H] = −2, 12.6 Gyr): their completeness is unchanged. So the
loss hits real streams whose populations differ from the template (300S is more metal-rich, [Fe/H] ≈ −1.4), whose
sequence is redder and spills into the red controls. The completeness figures above therefore apply to metal-poor
streams; streams near [Fe/H] ≈ −1.5 can be vetoed even when bright.

Files: `results/v2/` (groups, controls, threshold, known recovery, injections, evaluation log).
Post-freeze changes: `../CHANGELOG.md`.
