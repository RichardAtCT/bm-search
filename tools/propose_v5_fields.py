"""Propose untouched held-out fields for version 5 (all |b| > 30 grid fields are spent).

Rule, fixed before any v5 tuning:
  * candidate centres on a 3-degree grid; the whole 100 deg2 circle at |b| >= 20
  * no overlap with any of the 90 spent fields (config/fields.yaml, config/fields_survey.yaml)
  * at least 15 deg from the LMC and SMC centres (crowded, not a fair test)
  * order: random with a fixed seed (5), NOT richest-first (the audit flagged the bias);
    greedy, skipping any field that overlaps one already chosen
  * keep the first 12 that contain >= 5 known L/T/Y inside the v4 limits (so each field
    can be scored); report the counts only, never which objects
Writes out/fields/v5_heldout_proposal.csv. Counting known objects per field is what
propose_fields.py already did for every earlier choice (SPEC step 1).
"""
import sys

sys.path.insert(0, "src")
import numpy as np
import pandas as pd
import yaml
from astropy.coordinates import SkyCoord
import astropy.units as u

import common as C
from truth import at_epoch, load_refs

R = 5.642
SEED = 5
LMC, SMC = (80.894, -69.756), (13.187, -72.829)


def main():
    spent = []
    for p in ["config/fields.yaml", "config/fields_survey.yaml"]:
        spent += [(f["ra_deg"], f["dec_deg"]) for f in yaml.safe_load(open(p))["fields"].values()]
    spent = list(dict.fromkeys(spent))
    rows = []
    for dec in np.arange(-87, 88, 3.0):
        n = max(1, int(round(360 * np.cos(np.radians(dec)) / 3.0)))
        for ra in np.arange(n) * 360.0 / n:
            rows.append((round(float(ra), 4), float(dec)))
    g = pd.DataFrame(rows, columns=["ra_deg", "dec_deg"])
    c = SkyCoord(g.ra_deg.to_numpy() * u.deg, g.dec_deg.to_numpy() * u.deg)
    g["gal_b_deg"] = c.galactic.b.deg
    g["ecl_lat_deg"] = c.barycentrictrueecliptic.lat.deg
    g = g[np.abs(g.gal_b_deg) >= 20 + R].reset_index(drop=True)
    ok = np.ones(len(g), bool)
    for ra, dec in spent:
        ok &= C.angsep_deg(g.ra_deg.to_numpy(), g.dec_deg.to_numpy(), ra, dec) >= 2 * R
    for ra, dec in (LMC, SMC):
        ok &= C.angsep_deg(g.ra_deg.to_numpy(), g.dec_deg.to_numpy(), ra, dec) >= 15
    g = g[ok].sample(frac=1, random_state=SEED).reset_index(drop=True)

    cfg = C.load_pipeline_config()
    refs = load_refs(cfg)
    jy = float(C.mjd_to_jyear(cfg["epochs"]["catwise_mjd"]))
    ra, dec = at_epoch(refs, jy)
    mu = np.nan_to_num(C.total_pm(refs["pmra_arcsec_yr"], refs["pmdec_arcsec_yr"]))
    inlim = (refs["ref_w2_mag"] <= cfg["cuts"]["w2_max"]).to_numpy() & (mu >= cfg["cuts"]["pm_min_arcsec_yr"])
    cref = SkyCoord(ra * u.deg, dec * u.deg)
    chosen = []
    for _, f in g.iterrows():
        if any(C.angsep_deg(f.ra_deg, f.dec_deg, a["ra_deg"], a["dec_deg"]) < 2 * R for a in chosen):
            continue
        sep = cref.separation(SkyCoord(f.ra_deg * u.deg, f.dec_deg * u.deg)).deg
        m = sep <= R
        n_in = int((m & inlim).sum())
        if n_in < 5:
            continue
        chosen.append({**f.to_dict(), "n_known": int(m.sum()), "n_inside_limits": n_in})
        if len(chosen) == 12:
            break
    out = pd.DataFrame(chosen)
    C.write_csv(out, C.REPO / "out" / "fields" / "v5_heldout_proposal.csv")
    print(out.round(2).to_string(index=False))
    print("total inside limits:", out.n_inside_limits.sum())


if __name__ == "__main__":
    main()
