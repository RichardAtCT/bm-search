"""Triage T-like survey leads (W1-W2 >= 0.8) with deeper surveys on NOIRLab Data Lab.

For each lead: Legacy Surveys DR10 (morphology, z, unWISE W1/W2 forced photometry),
NOIRLab Source Catalog DR2 (optical motion), VHS DR5 (J, Ks), each matched at the position
the CatWISE motion predicts for that survey's epoch (radius 2.5" + 1" per 0.5"/yr of motion).
Cached per lead in data/raw/deep/. Post-selection only.

Verdicts (calibrated on 116 recovered known T/Y dwarfs, out/training/cold_triage_known.csv):
  galaxy or quasar    LS z detection with r - z < 2.5 (AGN and dusty galaxies have W1-W2 >= 0.8 too)
  cold, red optical   LS z detection, r - z >= 2.5 or no r, and z - W2 >= 4.4
  W2 not confirmed    LS has a source there whose forced unWISE W2 is > 1 mag fainter than CatWISE's:
                      the WISE detection is probably spurious
  cold, z-dropout     LS covers the spot but sees nothing (T/Y-like, or a spurious WISE source)
  cold, red J-W2      no LS; VHS J - W2 >= 2.5
  warm (L/M)          bluer than the above
  no deep coverage    outside LS DR10 and VHS
nsc_motion_agrees: NSC DR2 motion matches CatWISE (independent optical confirmation).
Usage: python tools/triage_cold_leads.py [OUTDIR]  (reads OUTDIR/leads_v5vet.csv, default out/v4_survey)
"""
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

TAP = "https://datalab.noirlab.edu/tap"
CACHE = Path("data/raw/deep")
EPOCH = {"ls": 2017.5, "nsc": 2016.0, "vhs": 2012.5}
COLS = {
    "ls": ("ls_dr10.tractor", "ra, dec, type, mag_z, mag_r, mag_g, mag_w1, mag_w2, nobs_z", "ra", "dec", 60.0),
    "nsc": ("nsc_dr2.object", "ra, dec, pmra, pmdec, pmraerr, pmdecerr, zmag, ymag, class_star, ndet", "ra", "dec", 15.0),
    "vhs": ("vhs_dr5.vhs_cat_v3", "ra2000 AS ra, dec2000 AS dec, japermag3 AS j, ksapermag3 AS ks, mergedclass",
            "ra2000", "dec2000", 15.0),
}


def run(q):
    import pyvo
    s = pyvo.dal.TAPService(TAP)
    err = ""
    for k in range(4):
        try:
            return s.run_sync(q, maxrec=200000).to_table().to_pandas()
        except Exception as e:
            err = str(e)
            time.sleep(10 * (k + 1))
    raise RuntimeError(err[:200])


def deep_batch(B):
    """Query each deep table once for a batch of leads (OR of cones), cache per lead."""
    todo = [L for _, L in B.iterrows() if not (CACHE / f"{L.source_id}.json").exists()]
    if not todo:
        return
    res = {}
    for k, (tab, cols, rc, dc, rad) in COLS.items():
        conds = " OR ".join(f"q3c_radial_query({rc}, {dc}, {L.ra_deg:.6f}, {L.dec_deg:.6f}, {rad / 3600:.6f}) = 't'"
                            for L in todo)
        res[k] = run(f"SELECT {cols} FROM {tab} WHERE {conds}")
    CACHE.mkdir(parents=True, exist_ok=True)
    for L in todo:
        out = {}
        pm = float(np.hypot(L.pmra_arcsec_yr, L.pmdec_arcsec_yr))
        for k, d in res.items():
            dt = EPOCH[k] - 2015.4
            ra = L.ra_deg + L.pmra_arcsec_yr * dt / 3600 / np.cos(np.radians(L.dec_deg))
            dec = L.dec_deg + L.pmdec_arcsec_yr * dt / 3600
            if len(d):
                d = d.assign(sep=np.hypot((d.ra - ra) * np.cos(np.radians(dec)), d.dec - dec) * 3600)
            if k == "ls":
                out["lscov"] = [{"nobs_z": float(d[d.sep <= 60].nobs_z.max())}] if len(d) and (d.sep <= 60).any() else []
            r = 2.5 + 2.0 * pm
            out[k] = d[d.sep <= r].to_dict(orient="records") if len(d) else []
        (CACHE / f"{L.source_id}.json").write_text(json.dumps(out, default=float))


def deep(L):
    return json.loads((CACHE / f"{L.source_id}.json").read_text())


def verdict(L, d):
    ls = pd.DataFrame(d["ls"])
    vhs = pd.DataFrame(d["vhs"])
    cov = pd.DataFrame(d["lscov"])
    res = {}
    if len(ls) and "sep" in ls:
        n = ls.sort_values("sep").iloc[0]
        pos = lambda x: x if (pd.notna(x) and x > 0) else np.nan
        res.update(ls_type=n.type, ls_z=pos(n.mag_z), ls_r=pos(n.mag_r), ls_g=pos(n.mag_g), ls_w2=n.mag_w2, ls_sep=n.sep)
    if len(vhs) and "sep" in vhs:
        n = vhs.sort_values("sep").iloc[0]
        res.update(vhs_j=n.j if n.j > 0 else np.nan, vhs_ks=n.ks if n.ks > 0 else np.nan, vhs_class=n.mergedclass)
    nsc = pd.DataFrame(d["nsc"])
    if len(nsc) and "sep" in nsc:
        n = nsc.sort_values("sep").iloc[0]
        res.update(nsc_pmra=n.pmra, nsc_pmdec=n.pmdec, nsc_pmraerr=n.pmraerr, nsc_class_star=n.class_star)
    # the LS source must be the WISE source: its forced unWISE W2 (AB; Vega = AB - 3.34) within 1 mag of CatWISE W2
    lsw2 = res.get("ls_w2", np.nan)
    res["ls_is_wise_source"] = bool(pd.notna(res.get("ls_z")) or pd.notna(res.get("ls_r"))) and \
        (not (pd.notna(lsw2) and lsw2 > 0) or abs(lsw2 - 3.34 - L.w2mpro) < 1.0)
    if not res["ls_is_wise_source"]:
        res["ls_z"], res["ls_r"] = np.nan, np.nan
    z, r = res.get("ls_z", np.nan), res.get("ls_r", np.nan)
    zw2 = z - L.w2mpro
    rz = r - z
    jw2 = res.get("vhs_j", np.nan) - L.w2mpro
    covered = bool(len(cov) and "nobs_z" in cov and (cov.nobs_z > 0).any())
    # calibrated on 116 recovered known T/Y dwarfs (out/training/cold_triage_known.csv):
    # 84% have r - z >= 2.5 or no r; galaxies/quasars with W1-W2 >= 0.8 have r - z ~ 1.
    # LS morphology is NOT used: moving T dwarfs are often fitted as REX/EXP in the stacks.
    if np.isfinite(z):
        if (np.isfinite(rz) and rz >= 2.5) or not np.isfinite(r):
            v = "cold, red optical" if zw2 >= 4.4 else "warm (L/M)"
        else:
            v = "galaxy or quasar"
    elif np.isfinite(jw2):
        v = "cold, red J-W2" if jw2 >= 2.5 else "warm (L/M)"
    elif covered and res.get("ls_type") is not None and not res["ls_is_wise_source"]:
        v = "W2 not confirmed"  # LS sees a source there, but its forced unWISE W2 is far fainter
    elif covered:
        v = "cold, z-dropout"
    else:
        v = "no deep coverage"
    nsc_ok = np.nan
    if pd.notna(res.get("nsc_pmra")) and pd.notna(res.get("nsc_pmraerr")) and res["nsc_pmraerr"] <= 30:
        e = max(0.03, 3 * np.hypot(res["nsc_pmraerr"], res["nsc_pmraerr"]) / 1000)
        nsc_ok = bool(np.hypot(res["nsc_pmra"] / 1000 - L.pmra_arcsec_yr, res["nsc_pmdec"] / 1000 - L.pmdec_arcsec_yr) < e
                      and np.hypot(res["nsc_pmra"], res["nsc_pmdec"]) / 1000 >= 0.05)
    res.update(z_minus_w2=zw2, r_minus_z=rz, vhs_j_minus_w2=jw2, nsc_motion_agrees=nsc_ok, deep_verdict=v)
    return res


def main():
    od = sys.argv[1] if len(sys.argv) > 1 else "out/v4_survey"
    A = pd.read_csv(f"{od}/leads_v5vet.csv")
    T = A[(A.w1w2 >= 0.8) & ~A.split_secondary & ~A.verdict.isin(["side-detection", "galaxy"])].reset_index(drop=True)
    print(len(T), "T-like leads (objects) to triage", flush=True)
    batches = [T.iloc[i:i + 25] for i in range(0, len(T), 25)]
    with ThreadPoolExecutor(3) as ex:
        for i, _ in enumerate(ex.map(deep_batch, batches)):
            print(f"  batch {i + 1}/{len(batches)}", flush=True)
    D = [deep(L) for _, L in T.iterrows()]
    R = pd.DataFrame([verdict(L, d) for (_, L), d in zip(T.iterrows(), D)])
    T = pd.concat([T, R], axis=1)
    T.to_csv(f"{od}/cold_leads_triage.csv", index=False)
    print(T.deep_verdict.value_counts().to_string())
    print(pd.crosstab(T.deep_verdict, T.nsc_motion_agrees.astype(str)))


if __name__ == "__main__":
    main()
