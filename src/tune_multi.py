"""Training-set evaluation over several role: dev fields at once (v3/v4 tuning).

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

# v4 grid: unTimely rescue threshold (None = off), companion channel (None = off),
# and the CatWISE motion S/N cut it might allow to tighten
GRID = {
    "pm_snr_min": [7.0, 8.0],
    "ut_pm_snr_min": [None, 5.0, 6.0],
    "cc_flags_clean": ["[0Pp]+", "[0PpHh]+"],
    "fast_pm_arcsec_yr": [None, 0.5],
}
LOOSEST = {"pm_snr_min": 7.0, "ut_pm_snr_min": 5.0, "companion_host_pm_min_arcsec_yr": 0.05,
           "cc_flags_clean": "[0PpHh]+", "max_nb_fast": 3, "fast_pm_arcsec_yr": 0.5}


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
        ut = C.derived_dir(n) / "untimely_pm.parquet"
        if ut.exists():
            xm = xm.merge(pd.read_parquet(ut), on="source_id", how="left")
        # speed: keep rows that pass the loosest grid setting (others can never survive)
        loose = dict(cfg["cuts"], **LOOSEST, chain_radius_arcsec=0)
        keep = apply_cuts(xm.copy(), loose)["survivor"].to_numpy()
        data[n] = (f, xm[keep].reset_index(drop=True))
    rows = []
    keys = list(GRID)
    for vals in itertools.product(*(GRID[k] for k in keys)):
        cuts = dict(cfg["cuts"], max_nb_fast=3, **dict(zip(keys, vals)))
        if cuts.get("fast_pm_arcsec_yr") is None:
            cuts["fast_pm_arcsec_yr"] = np.inf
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
