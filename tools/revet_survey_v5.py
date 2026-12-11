"""Re-vet the frozen-v4 survey leads (s01-s80) with the v5 vetting rules (tools/vet_v5.py).

Selection is untouched: this only re-labels the 8,722 leads v4 already produced.
Also flags rows that are extra CatWISE rows of one object (within 15" of a brighter lead row).
Writes out/v4_survey/leads_v5vet.csv and prints the verdict counts.
Usage: python tools/revet_survey_v5.py [s01 s02 ...]
"""
import sys

sys.path.insert(0, "tools")
sys.path.insert(0, "src")
import numpy as np
import pandas as pd

import vet_v5 as V
from select_candidates import split_groups

GCOLS = ["gaia_source_id", "gaia_g", "gaia_plx_mas", "gaia_plx_err_mas", "gaia_pmra_mas_yr", "gaia_pmdec_mas_yr", "gaia_ruwe"]


def field_leads(f):
    v = pd.read_csv(f"out/{f}/vet_notes.csv")
    v = v[v.auto_label == "lead"][["source_id", "source_name", "note", "h_w2"]]
    if not len(v):
        return None
    cw = pd.read_parquet(f"data/derived/{f}/catwise.parquet").drop_duplicates("source_id").set_index("source_id")
    xm = pd.read_parquet(f"data/derived/{f}/xmatch.parquet", columns=["source_id"] + GCOLS).drop_duplicates("source_id").set_index("source_id")
    ids = v.source_id.tolist()
    d = cw.reindex(ids)[["ra_deg", "dec_deg", "pmra_arcsec_yr", "pmdec_arcsec_yr", "w1mpro", "w2mpro", "w1w2", "w2snr"]]
    d = d.join(xm.reindex(ids))
    ut = f"data/derived/{f}/untimely_pm.parquet"
    try:
        u = pd.read_parquet(ut).drop_duplicates("source_id").set_index("source_id")
        d = d.join(u.reindex(ids)[[c for c in ["ut_pm_arcsec_yr", "ut_pm_snr"] if c in u]])
    except Exception:
        pass
    d = d.reset_index().rename(columns={"index": "source_id"}).merge(v, on="source_id")
    d["pm_arcsec_yr"] = np.hypot(d.pmra_arcsec_yr, d.pmdec_arcsec_yr)
    g = split_groups(d.ra_deg, d.dec_deg, 15.0)
    d["split_group"] = g
    d["split_secondary"] = d.groupby("split_group").w2snr.rank(ascending=False, method="first") > 1
    return d.assign(field=f)


def main():
    names = sys.argv[1:] or [f"s{i:02d}" for i in range(1, 81)]
    import os
    merge_only = names[:1] == ["merge"]
    dest = "out/v4_survey/leads_v5vet.csv"
    if merge_only:  # "merge" (survey s01-s80) or "merge OUTDIR f1 f2 ..."
        if len(names) > 2:
            dest, names = f"{names[1]}/leads_v5vet.csv", names[2:]
        else:
            names = [f"s{i:02d}" for i in range(1, 81)]
    out = []
    for f in names:
        pf = f"out/{f}/leads_v5vet.csv"
        if os.path.exists(pf):
            out.append(pd.read_csv(pf))
            continue
        if merge_only:
            continue
        d = field_leads(f)
        if d is None:
            continue
        m = V.verdicts(V.measure(d, f, ps1_workers=12))
        m.to_csv(pf, index=False)
        out.append(m)
        print(f, len(m), m.verdict.value_counts().to_dict(), flush=True)
    if not merge_only:
        return
    A = pd.concat(out, ignore_index=True)
    A.to_csv(dest, index=False)
    print(A.verdict.value_counts().to_string())
    print("objects (split rows merged):", (~A.split_secondary).sum(), "strong:", int(A.strong.sum()))


if __name__ == "__main__":
    main()
