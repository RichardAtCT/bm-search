"""Dev-field tuning helper: recovery and unknown counts over a grid of cuts.

Refuses any field that is not role: dev (CLAUDE.md: tune on the dev field only).
Reads data/derived/<field>/xmatch.parquet; writes out/<field>/tune_grid.csv.
Recovery is reported two ways: against known objects inside the W2 and motion
limits (SPEC), and against those also inside the colour limit (W1-W2 >= cut,
using the reference list's own CatWISE colour where we have one).
"""
from __future__ import annotations

import itertools
import sys

import numpy as np
import pandas as pd

import common as C
from select_candidates import apply_cuts
import truth as T

GRID = {
    "w2_max": [15.0, 15.5],
    "pm_snr_min": [6.0, 8.0, 10.0],
    "w1w2_min": [0.1, 0.15, 0.2],
    "max_nb": [2],
    "pm_sys_floor_arcsec_yr": [0.0],
    "bright_nb_min_ratio": [0.0, 1.0],
}


def main() -> None:
    args = C.field_arg_parser(__doc__.splitlines()[0]).parse_args()
    cfg = C.load_pipeline_config()
    field = C.get_field(args.field)
    if field.get("role") != "dev":
        sys.exit("tune_grid runs on the dev field only")
    C.guard_test_field(field)
    xm = pd.read_parquet(C.derived_dir(field["name"]) / "xmatch.parquet")
    # speed: drop rows that fail even the loosest grid values (they can never survive);
    # confirm a chosen setting with the full pipeline afterwards
    loose = dict(cfg["cuts"], **{k: (max(v) if k in ("w2_max", "max_nb") else min(v)) for k, v in GRID.items()})
    pre = apply_cuts(xm.copy(), loose)
    xm = xm[pre["survivor"].to_numpy()].reset_index(drop=True)
    print(f"{len(xm)} rows pass the loosest grid cuts")
    refs = T.load_refs(cfg)
    area = C.cap_area_deg2(field["radius_deg"])
    rows = []
    keys = list(GRID)
    for vals in itertools.product(*(GRID[k] for k in keys)):
        cuts = dict(cfg["cuts"], **dict(zip(keys, vals)))
        c2 = dict(cfg, cuts=cuts)
        df = apply_cuts(xm.copy(), cuts)
        known, surv = T.score(field, c2, refs, df)
        inl = known["inside_limits"].to_numpy(bool)
        col = pd.to_numeric(known["cw_w1w2"], errors="coerce").to_numpy(float)
        inl_col = inl & ~(np.isfinite(col) & (col < cuts["w1w2_min"]))
        rec = known["recovered"].to_numpy(bool)
        rows.append({**dict(zip(keys, vals)),
                     "n_inside": int(inl.sum()), "n_rec": int((rec & inl).sum()),
                     "n_inside_colour": int(inl_col.sum()), "n_rec_colour": int((rec & inl_col).sum()),
                     "n_unknown": int((surv["label"] == "unknown").sum()),
                     "unknown_per_deg2": round(float((surv["label"] == "unknown").sum()) / area, 2)})
    out = pd.DataFrame(rows)
    out["recovery"] = (out["n_rec"] / out["n_inside"]).round(3)
    out["recovery_colour"] = (out["n_rec_colour"] / out["n_inside_colour"]).round(3)
    C.write_csv(out, C.out_dir(field["name"]) / "tune_grid.csv")
    print(out.sort_values(["recovery", "n_unknown"], ascending=[False, True]).head(30).to_string(index=False))


if __name__ == "__main__":
    main()
