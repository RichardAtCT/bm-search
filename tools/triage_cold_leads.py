"""Triage T-like survey leads (W1-W2 >= 0.8) with deeper surveys on NOIRLab Data Lab.

For each lead: Legacy Surveys DR10 (morphology, z, unWISE W1/W2 forced photometry),
NOIRLab Source Catalog DR2 (optical motion), VHS DR5 (J, Ks), each matched at the position
the CatWISE motion predicts for that survey's epoch (radius 2.5" + 1" per 0.5"/yr of motion).
Cached per lead in data/raw/deep/. Post-selection only.

Verdicts:
  galaxy              LS DR10 extended (not PSF) and detected in z
  cold, z-dropout     no LS DR10 z detection within reach although LS covers the spot (z - W2 > ~8)
  cold, red z-W2      LS point source with z - W2 >= 5.0 (T dwarfs ~6-8; L ~4-5; M <= ~3.5)
  cold, red J-W2      VHS J - W2 >= 2.5 and not extended
  warm (L/M)          point source with z - W2 < 5.0 (and no J - W2 >= 2.5)
  no deep coverage    outside LS DR10 and VHS
Usage: python tools/triage_cold_leads.py  (reads out/v4_survey/leads_v5vet.csv)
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
Q = {
    "ls": "SELECT ra, dec, type, mag_z, mag_r, mag_g, mag_w1, mag_w2, nobs_z FROM ls_dr10.tractor "
          "WHERE q3c_radial_query(ra, dec, {ra}, {dec}, {r}) = 't'",
    "lscov": "SELECT TOP 1 nobs_z FROM ls_dr10.tractor WHERE q3c_radial_query(ra, dec, {ra}, {dec}, 0.02) = 't'",
    "nsc": "SELECT ra, dec, pmra, pmdec, pmraerr, pmdecerr, zmag, ymag, class_star, ndet, deltamjd FROM nsc_dr2.object "
           "WHERE q3c_radial_query(ra, dec, {ra}, {dec}, {r}) = 't'",
    "vhs": "SELECT ra2000 AS ra, dec2000 AS dec, japermag3 AS j, ksapermag3 AS ks, mergedclass FROM vhs_dr5.vhs_cat_v3 "
           "WHERE q3c_radial_query(ra2000, dec2000, {ra}, {dec}, {r}) = 't'",
}


def run(q):
    import pyvo
    s = pyvo.dal.TAPService(TAP)
    for k in range(4):
        try:
            return s.run_sync(q).to_table().to_pandas()
        except Exception as e:
            err = str(e)
            time.sleep(5 * (k + 1))
    return pd.DataFrame({"error": [err[:200]]})


def deep(L):
    f = CACHE / f"{L.source_id}.json"
    if f.exists():
        return json.loads(f.read_text())
    out = {}
    pm = float(np.hypot(L.pmra_arcsec_yr, L.pmdec_arcsec_yr))
    for k in ["ls", "nsc", "vhs", "lscov"]:
        ep = EPOCH.get(k, 2017.5)
        dt = ep - 2015.4
        ra = L.ra_deg + L.pmra_arcsec_yr * dt / 3600 / np.cos(np.radians(L.dec_deg))
        dec = L.dec_deg + L.pmdec_arcsec_yr * dt / 3600
        r = (2.5 + 2.0 * pm) / 3600
        d = run(Q[k].format(ra=ra, dec=dec, r=r))
        if len(d) and "ra" in d:
            d["sep"] = np.hypot((d.ra - ra) * np.cos(np.radians(dec)), d.dec - dec) * 3600
        out[k] = d.to_dict(orient="records")
    CACHE.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(out, default=float))
    return out


def verdict(L, d):
    ls = pd.DataFrame(d["ls"])
    vhs = pd.DataFrame(d["vhs"])
    cov = pd.DataFrame(d["lscov"])
    res = {}
    if len(ls) and "sep" in ls:
        n = ls.sort_values("sep").iloc[0]
        res.update(ls_type=n.type, ls_z=n.mag_z, ls_w2=n.mag_w2, ls_sep=n.sep)
    if len(vhs) and "sep" in vhs:
        n = vhs.sort_values("sep").iloc[0]
        res.update(vhs_j=n.j if n.j > 0 else np.nan, vhs_ks=n.ks if n.ks > 0 else np.nan, vhs_class=n.mergedclass)
    nsc = pd.DataFrame(d["nsc"])
    if len(nsc) and "sep" in nsc:
        n = nsc.sort_values("sep").iloc[0]
        res.update(nsc_pmra=n.pmra, nsc_pmdec=n.pmdec, nsc_pmraerr=n.pmraerr, nsc_class_star=n.class_star)
    zw2 = res.get("ls_z", np.nan) - L.w2mpro
    jw2 = res.get("vhs_j", np.nan) - L.w2mpro
    covered = len(cov) and "nobs_z" in cov and (cov.nobs_z > 0).any()
    ext = res.get("ls_type") not in (None, "PSF") and pd.notna(res.get("ls_type"))
    if ext and np.isfinite(res.get("ls_z", np.nan)):
        v = "galaxy"
    elif np.isfinite(zw2) and zw2 >= 5.0:
        v = "cold, red z-W2"
    elif np.isfinite(jw2) and jw2 >= 2.5 and res.get("vhs_class", 0) != 1:
        v = "cold, red J-W2"
    elif covered and not np.isfinite(res.get("ls_z", np.nan)):
        v = "cold, z-dropout"
    elif np.isfinite(zw2) or np.isfinite(jw2):
        v = "warm (L/M)"
    else:
        v = "no deep coverage"
    res.update(z_minus_w2=zw2, vhs_j_minus_w2=jw2, deep_verdict=v)
    return res


def main():
    A = pd.read_csv("out/v4_survey/leads_v5vet.csv")
    T = A[(A.w1w2 >= 0.8) & ~A.split_secondary & ~A.verdict.isin(["side-detection", "galaxy"])].reset_index(drop=True)
    print(len(T), "T-like leads (objects) to triage", flush=True)
    with ThreadPoolExecutor(6) as ex:
        D = list(ex.map(lambda r: deep(r[1]), T.iterrows()))
    R = pd.DataFrame([verdict(L, d) for (_, L), d in zip(T.iterrows(), D)])
    T = pd.concat([T, R], axis=1)
    T.to_csv("out/v4_survey/cold_leads_triage.csv", index=False)
    print(T.deep_verdict.value_counts().to_string())


if __name__ == "__main__":
    main()
