"""Best position and motion for each object: Gaia DR3 if it has a motion, else CatWISE2020, else the input list."""
from pathlib import Path

import numpy as np
import pandas as pd

DER = Path(__file__).resolve().parents[2] / "data/derived/spherex"

s = pd.read_csv(DER / "sample.csv")
n = pd.read_csv(DER / "neighbours.csv")
out = []
for r in s.itertuples():
    pm = np.nan_to_num([r.pmra_mas_yr, r.pmdec_mas_yr])
    q = n[n.key == r.key]
    rec = r._asdict()
    rec.pop("Index")
    rec["astrom"] = "input"
    for cat, ep, scale, tol in (("gaia", 2016.0, 1.0, 1.0), ("catwise", 2015.4, 1000.0, 2.0)):
        c = q[(q["cat"] == cat) & q.pmra.notna()]
        dt = ep - r.ref_epoch_jyear
        dx = (c.ra - r.ra_deg) * np.cos(np.radians(r.dec_deg)) * 3600 - pm[0] * dt / 1000
        dy = (c.dec - r.dec_deg) * 3600 - pm[1] * dt / 1000
        d = np.hypot(dx, dy)
        if r.role.startswith("companion") and cat == "catwise":
            continue  # keep the Gaia DR4 / CatWISE values of the shortlist
        if len(d) and d.min() < tol:
            b = c.loc[d.idxmin()]
            if r.role != "candidate" and np.hypot(b.pmra * scale - pm[0], b.pmdec * scale - pm[1]) > 150:
                continue  # wrong star
            rec.update(ra_deg=b.ra, dec_deg=b.dec, ref_epoch_jyear=ep, pmra_mas_yr=b.pmra * scale,
                       pmdec_mas_yr=b.pmdec * scale, astrom=cat, match_arcsec=d.min(), g_mag=b.g if cat == "gaia" else np.nan)
            break
    out.append(rec)
o = pd.DataFrame(out)
o.to_csv(DER / "sample_astrom.csv", index=False)
print(o.groupby(["role", "astrom"]).size())
c = o[o.role == "candidate"]
pm = np.hypot(c.pmra_mas_yr, c.pmdec_mas_yr) / 1000
print("candidate pm vs catalogue, max abs diff:", (pm - c.note.str.split("=").str[1].astype(float)).abs().max())
print(o[o.astrom == "input"][["key", "name"]].to_string())
