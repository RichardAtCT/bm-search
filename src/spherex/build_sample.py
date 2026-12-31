"""Build the SPHEREx sample: our candidates, plus known dwarfs used as controls.

Controls are single, normal-gravity UltracoolSheet dwarfs with spectroscopic types.
  template   : bright M6-M7.5 dwarfs, used to build the M6/M7 templates that the SPIFF grid lacks
  validation : M6-L7 dwarfs with the same W2 range as our candidates, used only to measure errors
Output: data/derived/spherex/sample.csv (positions at ref_epoch_jyear, motions in mas/yr)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
SHARED = Path("/mnt/project-files/bm-search")
OUT = REPO / "data/derived/spherex"
COLS = ["key", "role", "name", "ra_deg", "dec_deg", "ref_epoch_jyear", "pmra_mas_yr", "pmdec_mas_yr",
        "w2_mag", "spt_num", "spt_lit", "note"]


def controls(seed=20261231):
    u = pd.read_csv(REPO / "data/raw/spherex/ultracoolsheet_v2.1.0_main.csv", low_memory=False)
    num = lambda c: pd.to_numeric(u[c], errors="coerce")
    u["w2"], u["st"] = num("W2"), num("sptnum_formula")
    u["pr"], u["pd"] = num("pmra_formula"), num("pmdec_formula")
    null = lambda c: u[c].isna() | u[c].astype(str).str.strip().str.lower().isin(["null", "n", "none", "", "nan"])
    ok = (null("multiplesystem_unresolved_in_this_table") & null("has_higher_mass_companion") & null("youth_evidence")
          & null("exoplanet") & null("multiplesystem_resolved_in_this_table"))
    lit = u.spt_ir.where(~null("spt_ir"), u.spt_opt).astype(str)
    ok &= ~lit.str.contains(r"pec|sd|:|\+|blue|red|beta|gamma|\bVL|\bINT", case=False, regex=True)
    for c in ("grav_opt", "grav_ir"):
        g = u[c].astype(str).str.upper()
        ok &= null(c) | g.str.contains("FLD")
    ok &= u.pr.notna() & u.pd.notna() & u.w2.notna() & u.st.between(6, 17)
    ok &= u.glat_j2000.astype(float).abs() > 20
    u["lit"] = lit
    u = u[ok].copy()
    print("usable controls by integer type:", u.st.astype(int).value_counts().sort_index().to_dict())
    rng = np.random.default_rng(seed)
    pick = []
    for t in (6, 7):
        p = u[(u.st >= t) & (u.st < t + 1) & u.w2.between(9.5, 13.2)]
        pick.append(p.sample(min(10, len(p)), random_state=rng.integers(1e9)).assign(role="template"))
    for t in range(6, 17):
        p = u[(u.st >= t) & (u.st < t + 1) & u.w2.between(13.3, 15.4)]
        n = 8 if t <= 13 else 4
        pick.append(p.sample(min(n, len(p)), random_state=rng.integers(1e9)).assign(role="validation"))
    # second batch, added after the first look: the published M8/M9 templates did not fit known M8-M9 dwarfs,
    # so we build every template from bright dwarfs with our own extraction (disjoint from validation)
    used = pd.concat(pick)["name"]
    for t in range(8, 18):
        p = u[(u.st >= t) & (u.st < t + 1) & u.w2.between(9.5, 13.25) & ~u["name"].isin(used)]
        pick.append(p.sample(min(7, len(p)), random_state=rng.integers(1e9)).assign(role="template"))
    c = pd.concat(pick)
    return pd.DataFrame({"role": c.role, "name": c["name"], "ra_deg": c.ra_j2000_formula.astype(float),
                         "dec_deg": c.dec_j2000_formula.astype(float), "ref_epoch_jyear": 2000.0,
                         "pmra_mas_yr": c.pr, "pmdec_mas_yr": c.pd, "w2_mag": c.w2, "spt_num": c.st,
                         "spt_lit": c.lit, "note": ""})


def targets():
    c = pd.read_csv(SHARED / "skydex/findings/code/catwise-ultracool-ml-candidates/catalog.csv")
    # motions are filled from CatWISE/Gaia by neighbours.py
    a = pd.DataFrame({"role": "candidate", "name": c.designation, "ra_deg": c.ra_deg_ep2015p4,
                      "dec_deg": c.dec_deg_ep2015p4, "ref_epoch_jyear": 2015.4, "pmra_mas_yr": np.nan,
                      "pmdec_mas_yr": np.nan, "w2_mag": c.w2_mag, "spt_num": np.nan, "spt_lit": "",
                      "note": "pm_total_arcsec_yr=" + c.pm_total_arcsec_yr.astype(str)})
    s = pd.read_csv(SHARED / "wide-companions/shortlist.csv")
    s = s[s.tier.isin(["1", "2"])]
    b = pd.DataFrame({"role": "companion_t" + s.tier, "name": s.name, "ra_deg": s.ra2017, "dec_deg": s.dec2017,
                      "ref_epoch_jyear": 2017.5, "pmra_mas_yr": s.pmra_mas_yr,
                      "pmdec_mas_yr": s.pmdec_mas_yr, "w2_mag": pd.to_numeric(s.w2mpro, errors="coerce"),
                      "spt_num": np.nan, "spt_lit": s.spt_est.astype(str), "note": "sep_arcsec=" + s.sep_arcsec.round(1).astype(str)})
    return pd.concat([a, b])


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    d = pd.concat([targets(), controls()], ignore_index=True)
    d["key"] = [f"{r[:4]}{i:03d}" for i, r in enumerate(d.role)]
    d[COLS].to_csv(OUT / "sample.csv", index=False)
    print(d.role.value_counts().to_dict(), len(d))
