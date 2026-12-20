# Distant stellar streams in Legacy Surveys DR11 (Skydex hunt `new-stellar-streams`)

Work in progress. Rules: [`prereg/search_rules.md`](prereg/search_rules.md) (draft until marked FROZEN).

Pipeline (scripts in `src/`, working directory `/tmp/streams` on the VM):
1. `bin/sweep_one.sh` + `src/reduce_sweep.py`: download each DR11 south sweep, keep PSF stars (dereddened g, r).
2. `src/stream_randoms.py`: stream the DR11 randoms over HTTP into nside-512 coverage/depth/seeing maps.
3. `src/build_maps.py`, `src/aggregate_maps.py`: matched-filter counts per DM and filter, plus the template.
4. `src/run_search.py` (`TEMPLATE=comp`), `src/evaluate.py`: strip finder, merging, controls, known recovery.
5. `src/inject_run.py`: injection-recovery. `src/track_test.py`, `src/predict_msto.py`: Serpens-24 / CorBor-Serpens.

Data are not in git (sweeps ~18 GB reduced). The known-stream track list comes from galstreams (Mateu 2023).
