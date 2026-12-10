"""Training-set evaluation of named cut variants over many role: dev fields (v5).

Usage: BM_FIELDS=config/fields_v5.yaml python src/eval_v5.py [--fields dev test s01 ...]
Default fields: every role: dev field in the active fields file. Variants are defined in
VARIANTS below as overrides of config/pipeline.yaml cuts. Prints recovery inside limits
(overall, by W2 and by motion), unknowns per deg2; writes out/training/eval_v5.csv and
out/training/eval_v5_known.parquet (per known object, per variant).
Refuses any role: test field.
"""
from __future__ import annotations

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

import common as C
from select_candidates import apply_cuts
import truth as T

V4 = {"split_merge_arcsec": 0.0, "halo_mover_pm_min_arcsec_yr": None}
VARIANTS = {"v4": V4, "v5": {}}
for w2c in [16.0, 16.5]:
    for col in [0.8, 1.2]:
        for snr in [5.0, 7.0]:
            VARIANTS[f"cold_w2{w2c}_c{col}_snr{int(snr)}"] = {"w2_max_cold": w2c, "w1w2_cold": col, "w2snr_min_cold": snr}


def load(name):
    cfg = C.load_pipeline_config()
    f = C.get_field(name)
    if f.get("role") != "dev":
        raise SystemExit(f"{name} is not role: dev")
    C.guard_test_field(f)
    xm = pd.read_parquet(C.derived_dir(name) / "xmatch.parquet")
    ut = C.derived_dir(name) / "untimely_pm.parquet"
    if ut.exists():
        xm = xm.merge(pd.read_parquet(ut), on="source_id", how="left")
    # rows that can never survive any variant: fail the cheap per-row cuts at their loosest
    loose = dict(cfg["cuts"], chain_radius_arcsec=0, split_merge_arcsec=0, pm_snr_min=5.0, w2_max=16.5, w2snr_min=4.0,
                 w1w2_min=0.0, max_nb=4, max_nb_fast=4)
    d = apply_cuts(xm.copy(), loose)
    keep = d[[c for c in d.columns if c.startswith("cut_") and c not in ("cut_bright_nb", "cut_gaia_star", "cut_flags")]].all(axis=1)
    return name, f, xm[keep.to_numpy()].reset_index(drop=True)


def score_one(args):
    name, f, xm, vname, over = args
    cfg = C.load_pipeline_config()
    refs = T.load_refs(cfg)
    cuts = dict(cfg["cuts"], **over)
    known, surv = T.score(f, dict(cfg, cuts=cuts), refs, apply_cuts(xm.copy(), cuts))
    known = known.assign(field=name, variant=vname)
    return name, vname, known, int((surv["label"] == "unknown").sum())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fields", nargs="*")
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    names = a.fields or [n for n, f in C.load_fields()["fields"].items() if f.get("role") == "dev"]
    with ProcessPoolExecutor(a.workers) as ex:
        data = list(ex.map(load, names))
        jobs = [(n, f, xm, v, o) for n, f, xm in data for v, o in VARIANTS.items()]
        res = list(ex.map(score_one, jobs))
    K = pd.concat([r[2] for r in res], ignore_index=True)
    unk = pd.DataFrame([(r[0], r[1], r[3]) for r in res], columns=["field", "variant", "unknown"])
    rows = []
    for v in VARIANTS:
        k = K[(K.variant == v) & K.inside_limits.astype(bool)]
        rec = k.recovered.astype(bool)
        pm = pd.to_numeric(k.limit_pm_arcsec_yr, errors="coerce")
        row = {"variant": v, "recovered": f"{int(rec.sum())}/{len(k)}", "recovery": round(rec.mean(), 4),
               "unknown_per_deg2": round(unk[unk.variant == v].unknown.sum() / (100 * len(names)), 3)}
        # extra sample for the cold channel: known T/Y (or W1-W2 >= 0.8) with 15.5 < W2 <= 16.5, pm >= 0.1
        ka = K[K.variant == v]
        w2 = pd.to_numeric(ka.limit_w2_mag, errors="coerce")
        pma = pd.to_numeric(ka.limit_pm_arcsec_yr, errors="coerce")
        tcls = ka.spt_class.astype(str).isin(["T", "Y"]) if "spt_class" in ka else False
        ext = (w2 > 15.5) & (w2 <= 16.5) & (pma >= 0.1) & tcls
        row["faint_T_15.5-16.5"] = f"{int(ka.recovered.astype(bool)[ext].sum())}/{int(ext.sum())}"
        for lo, hi in [(0.1, 0.25), (0.25, 0.5), (0.5, 1.0), (1.0, 99)]:
            m = (pm >= lo) & (pm < hi)
            row[f"pm_{lo}-{hi}"] = f"{int(rec[m].sum())}/{int(m.sum())}"
        rows.append(row)
    out = pd.DataFrame(rows)
    o = C.REPO / "out" / "training"
    o.mkdir(parents=True, exist_ok=True)
    out.to_csv(o / "eval_v5.csv", index=False)
    K.drop(columns=[c for c in K.columns if K[c].dtype == object and c not in ("ref_name", "spt", "field", "variant", "miss_reason", "cw_failed_cuts", "cw_first_failed_cut", "spt_class", "ref_list")], errors="ignore").to_parquet(o / "eval_v5_known.parquet")
    print(f"{len(names)} fields")
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
