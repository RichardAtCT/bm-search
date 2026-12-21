# Changes after the freeze (2026-12-20 12:05Z)

- 12:20Z `src/track_test.py`: drop repeated consecutive track points before densifying the polyline.
  The CorBor-Serpens orbit track had one duplicated time step, which made the great-circle interpolation divide
  by zero and the run stop with no stars. Bug fix only; no statistic, cut or track changed. Serpens-24 was
  unaffected (its result was computed before the fix and is identical in logic).
- `src/robust_track.py` (new, not preregistered): fit-range and background-order robustness checks for the
  targeted tests. Reported separately from the preregistered statistic.
- 2026-12-20 `src/pm_track.py`, `src/pm_nulls.py`, `src/pm_diag.py` (new, not preregistered, exploratory): Gaia DR4
  proper-motion cleaning of the DR11 stars along the Serpens-24 and CorBor-Serpens tracks, asked for after the
  frozen run ("dig deeper"). Gaia queries go to the ESA archive (gaiadr4.gaia_source) because the GAVO mirror
  timed out on 1.5 deg cones; `gaia_pm.tap` now takes the service URL and records it in the cache metadata.
  Nothing in the frozen search or its threshold changed.

# v2 changes after the freeze (2026-12-21 06:34Z)

- Step A was started before the freeze but its output was never read; the run was interrupted and redone after
  the freeze from scratch.
- `src/inject_run_v2.py`: new option `CTRL_ALL_DM=1` (post-freeze diagnostic, not preregistered). The frozen
  injection test scanned the control filters only at the DM nearest the injection, while the evaluation's contrast
  veto takes the largest control Z over all DMs. The diagnostic reruns 300 dev injections with controls at all DMs to
  measure how much completeness this costs. The frozen completeness numbers are reported unchanged beside it.
  Result: completeness unchanged (50% near muV 34.0); the matching v1-statistic diagnostic run was stopped as not needed.
