"""Training-set evaluation over several role: dev fields at once (v3 tuning).

Usage: python src/tune_multi.py dev test test2
Prints recovery inside limits and unknown survivors per field and in total for each
setting in GRID; writes out/tune_multi.csv. Refuses any role: test field.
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
    "w1w2_min": [0.1, 0.15],
    "pm_snr_min": [6.0, 7.0, 8.0],
    "bright_nb_max_g_minus_w2": [None, 0.0],
}


def main() -> None:
    names = sys.argv[1:]
    cfg = C.load_pipeline_config()
    refs = T.load_refs(cfg)
    data = {}
    for n in names:
        f = C.get_field(n)
        if f.get("role") != "dev":
            sys.exit(f"{n} is not role: dev")
        C.guard_test_field(f)
        xm = pd.read_parquet(C.derived_dir(n) / "xmatch.parquet")
        # speed: keep rows that pass the loosest grid setting (others can never survive)
        loose = dict(cfg["cuts"], w1w2_min=min(GRID["w1w2_min"]), pm_snr_min=min(GRID["pm_snr_min"]),
                     bright_nb_max_g_minus_w2=0.0, chain_radius_arcsec=0)
        keep = apply_cuts(xm.copy(), loose)["survivor"].to_numpy()
        data[n] = (f, xm[keep].reset_index(drop=True))
    rows = []
    keys = list(GRID)
    for vals in itertools.product(*(GRID[k] for k in keys)):
        cuts = dict(cfg["cuts"], **dict(zip(keys, vals)))
        row = dict(zip(keys, vals))
        tot_in = tot_rec = tot_unk = 0
        for n, (f, xm) in data.items():
            known, surv = T.score(f, dict(cfg, cuts=cuts), refs, apply_cuts(xm.copy(), cuts))
            inl = known["inside_limits"].to_numpy(bool)
            rec = int((known["recovered"].to_numpy(bool) & inl).sum())
            unk = int((surv["label"] == "unknown").sum())
            row[f"{n}_rec"] = f"{rec}/{int(inl.sum())}"
            row[f"{n}_unk"] = unk
            tot_in += int(inl.sum()); tot_rec += rec; tot_unk += unk
        row.update(total_rec=f"{tot_rec}/{tot_in}", recovery=round(tot_rec / tot_in, 3), unknown_per_deg2=round(tot_unk / (100 * len(data)), 2))
        rows.append(row)
    out = pd.DataFrame(rows)
    C.write_csv(out, C.REPO / C.out_dir("training").relative_to(C.REPO) / "tune_multi.csv")
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
