"""Step 9: misses.csv for in-scope truth companions (both halves, labelled), refining
'no motion-matched row' with an IRSA CatWISE cone (5") around the companion: either it is not in
CatWISE at all (usually the bright host's halo) or its CatWISE motion is outside the join tolerance.
Cone results cached in data/raw/companions/miss_cones.csv."""
import json, datetime as dt
import numpy as np, pandas as pd, pyvo
from comp_common import REPO, move_deg, CATWISE_JYEAR

def main():
    d = REPO / "data/derived/companions"
    t = pd.concat([pd.read_csv(d / f"score_{s}.csv") for s in ("tune", "heldout")])
    m = t[(t.scope == "in") & ~t.found].copy()
    cache = REPO / "data/raw/companions/miss_cones.csv"
    if cache.exists():
        cz = pd.read_csv(cache)
    else:
        s = pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP"); rows = []
        ra, dec = move_deg(m.ra_deg, m.dec_deg, m.pmra_mas_yr.fillna(0), m.pmdec_mas_yr.fillna(0), m.epoch_jyear, CATWISE_JYEAR)
        for n, r, dd in zip(m.name, ra, dec):
            q = (f"SELECT source_name, pmra, pmdec, sigpmra, sigpmdec, w1mpro, w2mpro, nb, cc_flags FROM catwise_2020 "
                 f"WHERE CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{r},{dd},{5/3600}))=1")
            x = s.search(q).to_table().to_pandas()
            rows.append({"name": n, "n_catwise_5as": len(x), **(x.sort_values("w2mpro").iloc[0].to_dict() if len(x) else {})})
        cz = pd.DataFrame(rows); cz.to_csv(cache, index=False)
        cache.with_suffix(".json").write_text(json.dumps({"query": "catwise_2020 cone 5 arcsec per miss", "utc": dt.datetime.now(dt.UTC).isoformat()}))
    m = m.merge(cz, on="name", how="left")
    hp_ra, hp_de = m.host_pmra_mas_yr, m.host_pmdec_mas_yr
    out_tol = ((m.pmra * 1000 - hp_ra).abs() > 50 + 0.2 * hp_ra.abs()) | ((m.pmdec * 1000 - hp_de).abs() > 50 + 0.2 * hp_de.abs())
    reason = np.where(m.why_A != "no motion-matched row", "channel A cut: " + m.why_A.astype(str),
              np.where(m.n_catwise_5as.fillna(0) == 0, "not in CatWISE (host halo or blend)",
              np.where(out_tol, "CatWISE motion outside join tolerance", "CatWISE row present but not joined (check)")))
    m["reason"] = reason
    m["reason_B"] = m.why_B
    keep = ["split", "name", "spt", "ref", "host_name", "sep_arcsec", "sep_au", "host_g", "host_pm_mas_yr", "w2_lit", "cw_w2",
            "cw_w1w2", "cw_pm_snr", "reason", "reason_B"]
    m[keep].to_csv(d / "misses.csv", index=False)
    print(m.groupby(["split", "reason"]).size())


if __name__ == "__main__":
    main()
