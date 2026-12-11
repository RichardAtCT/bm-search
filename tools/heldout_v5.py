"""Score the frozen v5 (and v4: same code, the three v5 selection settings off) on h01-h12.

Run ONCE, after the freeze (prereg/thresholds.md, version 5). Needs, per field, the
outputs of query_catwise, crossmatch_gaia and untimely_pm (main mode only; the red-source
trial is off in v5). Writes out/v5_heldout/:
  recovery.csv       pooled recovery inside the limits with a 68% Wilson interval, by W2,
                     motion and type, for v5 and v4; cold-channel T at W2 15.5-16.0;
                     unknowns per deg2
  known.csv          every known object, per version, with the reason for each miss
Usage: BM_FIELDS=config/fields_v5.yaml python tools/heldout_v5.py [h01 ...]
"""
import sys

sys.path.insert(0, "src")
import numpy as np
import pandas as pd

import common as C
import truth as T
from select_candidates import apply_cuts, load_xmatch

V4 = {"split_merge_arcsec": 0.0, "halo_mover_pm_min_arcsec_yr": None, "w2_max_cold": None}
VERSIONS = {"v5": {}, "v4": V4}


def wilson68(k, n, z=1.0):
    if n == 0:
        return np.nan, np.nan
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return round(c - h, 3), round(c + h, 3)


def rec_row(label, k):
    n, r = len(k), int(k.recovered.astype(bool).sum())
    lo, hi = wilson68(r, n)
    return {"subset": label, "recovered": r, "n": n, "recovery": round(r / n, 3) if n else np.nan,
            "lo68": lo, "hi68": hi}


def main():
    cfg = C.load_pipeline_config()
    refs = T.load_refs(cfg)
    names = sys.argv[1:] or [f"h{i:02d}" for i in range(1, 13)]
    K, U = [], []
    for name in names:
        f = C.get_field(name)
        C.guard_test_field(f)  # refuses unless frozen
        xm = load_xmatch(C.derived_dir(name), red=False)
        for v, over in VERSIONS.items():
            cuts = dict(cfg["cuts"], **over)
            known, surv = T.score(f, dict(cfg, cuts=cuts), refs, apply_cuts(xm.copy(), cuts))
            K.append(known.assign(field=name, version=v))
            U.append((name, v, int((surv["label"] == "unknown").sum()), np.pi * f["radius_deg"] ** 2))
    K = pd.concat(K, ignore_index=True)
    U = pd.DataFrame(U, columns=["field", "version", "unknown", "area_deg2"])
    rows = []
    for v in VERSIONS:
        k = K[K.version == v]
        ins = k[k.inside_limits.astype(bool)]
        w2 = pd.to_numeric(ins.limit_w2_mag, errors="coerce")
        pm = pd.to_numeric(ins.limit_pm_arcsec_yr, errors="coerce")
        sub = [("all inside limits", ins)]
        sub += [(f"W2 {lo}-{hi}", ins[(w2 >= lo) & (w2 < hi)]) for lo, hi in [(0, 13), (13, 14), (14, 15), (15, 15.5)]]
        sub += [(f"pm {lo}-{hi}", ins[(pm >= lo) & (pm < hi)]) for lo, hi in [(0.1, 0.25), (0.25, 0.5), (0.5, 1.0), (1.0, 99)]]
        sub += [(f"type {c}", ins[ins.spt_class.astype(str) == c]) for c in ["L", "T", "Y"]]
        w2a = pd.to_numeric(k.limit_w2_mag, errors="coerce")
        pma = pd.to_numeric(k.limit_pm_arcsec_yr, errors="coerce")
        tcls = k.spt_class.astype(str).isin(["T", "Y"])
        sub += [("cold: T/Y at W2 15.5-16.0, pm>=0.1", k[(w2a > 15.5) & (w2a <= 16.0) & (pma >= 0.1) & tcls])]
        for lab, s in sub:
            rows.append(dict(version=v, **rec_row(lab, s)))
        u = U[U.version == v]
        rows.append(dict(version=v, subset="unknowns per deg2", recovered=int(u.unknown.sum()), n=np.nan,
                         recovery=round(u.unknown.sum() / u.area_deg2.sum(), 3), lo68=np.nan, hi68=np.nan))
    R = pd.DataFrame(rows)
    o = C.REPO / "out" / "v5_heldout"
    o.mkdir(parents=True, exist_ok=True)
    R.to_csv(o / "recovery.csv", index=False)
    keep = [c for c in ["field", "version", "ref_name", "ref_list", "spt", "spt_class", "limit_w2_mag", "limit_pm_arcsec_yr",
                        "inside_limits", "recovered", "catwise_source_id", "cw_failed_cuts", "miss_reason"] if c in K]
    K[keep].to_csv(o / "known.csv", index=False)
    U.to_csv(o / "unknowns.csv", index=False)
    print(R.to_string(index=False))


if __name__ == "__main__":
    main()
