"""Step 1 helper: count known L/T/Y dwarfs in candidate ~100 deg^2 fields.

SPEC step 1: count the known L/T dwarfs in each candidate field from the reference
lists BEFORE choosing, so both fields have enough to score against. This only
counts objects; it never runs the pipeline on a field.

Candidate centres lie on a grid; a field qualifies if its whole circle has
|b| > 30 deg. Ecliptic latitude is recorded because WISE is deeper towards the
ecliptic poles, so a dev/test pair should have similar |ecliptic latitude|.

Output: out/field_proposals.csv (all candidates) and out/field_pairs.csv
(suggested non-overlapping dev/test pairs). Richard picks; see CLAUDE.md.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u

import common as C
from truth import at_epoch, load_refs

RADIUS_DEG = 5.642  # 100 deg^2


def candidate_centres(step_deg: float = 6.0) -> pd.DataFrame:
    rows = []
    for dec in np.arange(-84, 85, step_deg):
        n = max(1, int(round(360 * np.cos(np.radians(dec)) / step_deg)))
        for ra in np.arange(n) * 360.0 / n:
            rows.append((ra, dec))
    df = pd.DataFrame(rows, columns=["ra_deg", "dec_deg"])
    c = SkyCoord(df["ra_deg"].to_numpy() * u.deg, df["dec_deg"].to_numpy() * u.deg)
    df["gal_b_deg"] = c.galactic.b.deg
    df["ecl_lat_deg"] = c.barycentrictrueecliptic.lat.deg
    return df[np.abs(df["gal_b_deg"]) > 30 + RADIUS_DEG].reset_index(drop=True)


def main() -> None:
    cfg = C.load_pipeline_config()
    refs = load_refs(cfg)
    jy = float(C.mjd_to_jyear(cfg["epochs"]["catwise_mjd"]))
    ra, dec = at_epoch(refs, jy)
    mu = np.nan_to_num(C.total_pm(refs["pmra_arcsec_yr"], refs["pmdec_arcsec_yr"]))
    inlim = (refs["ref_w2_mag"] <= cfg["cuts"]["w2_max"]).to_numpy() & (mu >= cfg["cuts"]["pm_min_arcsec_yr"])
    cands = candidate_centres()
    cref = SkyCoord(ra * u.deg, dec * u.deg)
    out = []
    for _, f in cands.iterrows():
        sep = cref.separation(SkyCoord(f["ra_deg"] * u.deg, f["dec_deg"] * u.deg)).deg
        m = sep <= RADIUS_DEG
        cls = refs["spt_class"][m]
        out.append({**f.to_dict(), "radius_deg": RADIUS_DEG,
                    "n_L": int((cls == "L").sum()), "n_T": int((cls == "T").sum()), "n_Y": int((cls == "Y").sum()),
                    "n_known": int(m.sum()), "n_inside_limits": int((m & inlim).sum())})
    df = pd.DataFrame(out).sort_values("n_inside_limits", ascending=False)
    o = C.out_dir("fields")
    C.write_csv(df, o / "field_proposals.csv")

    # pairs: non-overlapping, similar |ecliptic latitude|, both rich
    top = df.head(40).reset_index(drop=True)
    pairs = []
    for i in range(len(top)):
        for j in range(i + 1, len(top)):
            a, b = top.iloc[i], top.iloc[j]
            if C.angsep_deg(a["ra_deg"], a["dec_deg"], b["ra_deg"], b["dec_deg"]) < 2 * RADIUS_DEG + 2:
                continue
            pairs.append({"a_ra": a["ra_deg"], "a_dec": a["dec_deg"], "a_n_inside": a["n_inside_limits"],
                          "b_ra": b["ra_deg"], "b_dec": b["dec_deg"], "b_n_inside": b["n_inside_limits"],
                          "d_abs_ecl_lat": abs(abs(a["ecl_lat_deg"]) - abs(b["ecl_lat_deg"])),
                          "min_n_inside": min(a["n_inside_limits"], b["n_inside_limits"])})
    p = pd.DataFrame(pairs)
    if len(p):
        p = p[p["d_abs_ecl_lat"] < 15].sort_values(["min_n_inside", "d_abs_ecl_lat"], ascending=[False, True])
    C.write_csv(p.head(20), o / "field_pairs.csv")
    print(df.head(10).to_string(index=False))


if __name__ == "__main__":
    main()
