"""Step 7: SIMBAD (CfA mirror; Strasbourg TAP 404 on 2026-12-11) upload match of every candidate within 3"
of its position moved to J2000; also records SIMBAD's nearest object to the host.
Adds simbad_* columns to data/derived/companions/candidates_all.csv -> candidates_simbad.csv.
Cached: data/raw/companions/simbad_match.csv with the query text."""
import json, datetime as dt
import numpy as np, pandas as pd, pyvo
from astropy.table import Table
from comp_common import REPO, move_deg, GAIA_DR4_JYEAR

TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap"
Q = """SELECT u.cid, b.main_id, b.otype, b.sp_type, b.ra, b.dec,
DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', u.cra, u.cdec)) * 3600 AS d_arcsec
FROM TAP_UPLOAD.c AS u, basic AS b
WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', u.cra, u.cdec, 3.0/3600.0)) = 1"""


def main():
    d = REPO / "data/derived/companions"
    c = pd.read_csv(d / "candidates_all.csv"); c["cid"] = np.arange(len(c))
    ra, dec = move_deg(c.ra2017, c.dec2017, c.pmra_mas_yr, c.pmdec_mas_yr, GAIA_DR4_JYEAR, 2000.0)
    cache = REPO / "data/raw/companions/simbad_match.csv"
    if cache.exists():
        m = pd.read_csv(cache)
    else:
        s = pyvo.dal.TAPService(TAP); parts = []
        for lo in range(0, len(c), 500):
            t = Table({"cid": c.cid.values[lo:lo+500], "cra": np.asarray(ra)[lo:lo+500], "cdec": np.asarray(dec)[lo:lo+500]})
            parts.append(s.run_sync(Q, uploads={"c": t}).to_table().to_pandas())
        m = pd.concat(parts, ignore_index=True); m.to_csv(cache, index=False)
        (cache.with_suffix(".json")).write_text(json.dumps({"query": Q, "service": TAP, "utc": dt.datetime.now(dt.UTC).isoformat()}))
    m = m.sort_values("d_arcsec").drop_duplicates("cid")
    c = c.merge(m.rename(columns={"main_id": "simbad_id", "otype": "simbad_otype", "sp_type": "simbad_sptype",
                                  "d_arcsec": "simbad_d_arcsec"})[["cid", "simbad_id", "simbad_otype", "simbad_sptype", "simbad_d_arcsec"]],
                on="cid", how="left")
    c.to_csv(d / "candidates_simbad.csv", index=False)
    cc = c[c.status == "candidate companion"]
    print("candidates with a SIMBAD object within 3\":", cc.simbad_id.notna().sum(), "of", len(cc))
    print(cc.simbad_otype.value_counts().head(15))


if __name__ == "__main__":
    main()
