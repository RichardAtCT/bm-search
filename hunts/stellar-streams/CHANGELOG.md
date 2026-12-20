# Changes after the freeze (2026-12-20 12:05Z)

- 12:20Z `src/track_test.py`: drop repeated consecutive track points before densifying the polyline.
  The CorBor-Serpens orbit track had one duplicated time step, which made the great-circle interpolation divide
  by zero and the run stop with no stars. Bug fix only; no statistic, cut or track changed. Serpens-24 was
  unaffected (its result was computed before the fix and is identical in logic).
- `src/robust_track.py` (new, not preregistered): fit-range and background-order robustness checks for the
  targeted tests. Reported separately from the preregistered statistic.
