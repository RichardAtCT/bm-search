"""Measure the v5 vetting on training data: known L/T dwarfs vs v4 "not red" leads.

Samples (seed 1) up to N recovered known L/T/Y dwarfs from the 80 spent survey fields and N
v4 leads the old chain called "not red" (mostly M dwarfs), runs tools/vet_v5.measure on both,
and prints verdict rates by spectral type, for RULES as set in vet_v5.py.
Writes out/training/vet_v5_calibration.csv.
Usage: python tools/calibrate_vet_v5.py [N]
"""
import glob
import sys

sys.path.insert(0, "tools")
sys.path.insert(0, "src")
import numpy as np
import pandas as pd

import vet_v5 as V

N = int(sys.argv[1]) if len(sys.argv) > 1 else 400
COLS = ["source_id", "ra_deg", "dec_deg", "pmra_arcsec_yr", "pmdec_arcsec_yr", "w1mpro", "w2mpro", "w1w2"]
GCOLS = ["gaia_plx_mas", "gaia_plx_err_mas", "gaia_pmra_mas_yr", "gaia_pmdec_mas_yr"]


def catwise_rows(field, ids):
    cw = pd.read_parquet(f"data/derived/{field}/catwise.parquet").drop_duplicates("source_id").set_index("source_id")
    xm = pd.read_parquet(f"data/derived/{field}/xmatch.parquet", columns=["source_id"] + GCOLS).drop_duplicates("source_id").set_index("source_id")
    ids = [i for i in ids if i in cw.index]
    out = cw.loc[ids].reset_index()[COLS]
    return out.join(xm.reindex(ids).reset_index(drop=True))


def main():
    kn, ld = [], []
    for f in sorted(glob.glob("data/derived/s*/known.parquet")):
        fld = f.split("/")[2]
        k = pd.read_parquet(f)
        k = k[k.recovered.astype(bool) & k.catwise_source_id.notna()]
        if len(k):
            r = catwise_rows(fld, k.catwise_source_id.tolist())
            r = r.merge(k[["catwise_source_id", "spt", "spt_class"]].rename(columns={"catwise_source_id": "source_id"}), on="source_id")
            kn.append(r.assign(field=fld, kind="known"))
        lv = f"out/{fld}/leads_vetted.csv"
        try:
            l = pd.read_csv(lv)
        except Exception:
            continue
        l = l[l.verdict == "not red"]
        if len(l):
            r = catwise_rows(fld, l.source_id.tolist()).merge(l[["source_id", "note"]], on="source_id")
            ld.append(r.assign(field=fld, kind="v4 not-red lead"))
    K = pd.concat(kn, ignore_index=True).drop_duplicates("source_id").sample(frac=1, random_state=1).head(N)
    L = pd.concat(ld, ignore_index=True).drop_duplicates("source_id").sample(frac=1, random_state=1).head(N)
    allr = pd.concat([K, L], ignore_index=True)
    m = V.measure(allr, "calib")
    m.to_parquet("out/training/vet_v5_calibration_measured.parquet")
    report(m)


def sub_type(s):
    s = str(s)
    if s.startswith("L"):
        try:
            return "L0-L4" if float(s[1:].split()[0].rstrip("pβγδ:?")[:3] or 0) < 5 else "L5-L9"
        except ValueError:
            return "L?"
    if s.startswith("T"):
        try:
            return "T0-T4" if float(s[1:].split()[0].rstrip("pβγδ:?")[:3] or 0) < 5 else "T5+"
        except ValueError:
            return "T?"
    return s[:1] or "?"


def report(m, rules=None):
    v = V.verdicts(m, rules or V.RULES)
    v["group"] = np.where(v.kind == "known", v.spt.map(sub_type), "v4 not-red lead")
    good = v.verdict.isin(V.KEPT)
    t = v.assign(kept=good).groupby("group").agg(n=("kept", "size"), kept=("kept", "mean"))
    t = t.join(pd.crosstab(v.group, v.verdict))
    print(t.round(2).to_string())
    t.to_csv("out/training/vet_v5_calibration.csv")
    return v


if __name__ == "__main__":
    main()
