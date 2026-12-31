"""Gaia DR3 + CatWISE2020 sources around every sample object, plus motions for the candidates.

One upload query per 20 objects, run in parallel (IRSA TAP; Gaia and CatWISE are both there).
Outputs: data/raw/spherex/gaia_<n>.csv, catwise_<n>.csv (cached), data/derived/spherex/neighbours.csv
"""
import io
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pyvo
from astropy.table import Table

REPO = Path(__file__).resolve().parents[2]
RAW, DER = REPO / "data/raw/spherex", REPO / "data/derived/spherex"
RADIUS_DEG = 70 / 3600
Q = {
    "gaia": """SELECT h.k, c.ra, c.dec, c.pmra, c.pmdec, c.parallax, c.parallax_error, c.phot_g_mean_mag AS g, c.phot_rp_mean_mag AS rp
FROM TAP_UPLOAD.hosts AS h, gaia_dr3_source AS c
WHERE CONTAINS(POINT('ICRS', c.ra, c.dec), CIRCLE('ICRS', h.hra, h.hdec, %f)) = 1""" % RADIUS_DEG,
    "catwise": """SELECT h.k, c.ra, c.dec, c.pmra, c.pmdec, c.sigpmra, c.sigpmdec, c.w1mpro, c.w2mpro, c.cc_flags
FROM TAP_UPLOAD.hosts AS h, catwise_2020 AS c
WHERE CONTAINS(POINT('ICRS', c.ra, c.dec), CIRCLE('ICRS', h.hra, h.hdec, %f)) = 1""" % RADIUS_DEG,
}


def run(job):
    kind, n, hosts = job
    path = RAW / f"{kind}_{n:02d}.csv"
    if path.exists():
        return pd.read_csv(path)
    svc = pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP")
    for attempt in range(4):
        try:
            r = svc.run_sync(Q[kind], uploads={"hosts": hosts}, maxrec=200000).to_table().to_pandas()
            break
        except Exception as e:  # network or server hiccup
            print(kind, n, "retry", str(e)[:200], flush=True)
            time.sleep(5 * (attempt + 1))
    else:
        raise RuntimeError(f"{kind} {n} failed")
    r.to_csv(path, index=False)
    path.with_suffix(".json").write_text(json.dumps({"query": Q[kind], "utc": time.strftime("%FT%TZ", time.gmtime()), "rows": len(r)}))
    print(kind, n, len(r), flush=True)
    return r


if __name__ == "__main__":
    s = pd.read_csv(DER / "sample.csv")
    # centre on the 2025.7 position so fast movers stay central (candidate motions still unknown: small)
    dt = 2025.7 - s.ref_epoch_jyear
    s["hdec"] = s.dec_deg + s.pmdec_mas_yr.fillna(0) * dt / 3.6e6
    s["hra"] = s.ra_deg + s.pmra_mas_yr.fillna(0) * dt / 3.6e6 / np.cos(np.radians(s.dec_deg))
    s["k"] = np.arange(len(s))
    jobs = [(kind, i, Table.from_pandas(s.iloc[i * 20:(i + 1) * 20][["k", "hra", "hdec"]]))
            for kind in Q for i in range(int(np.ceil(len(s) / 20)))]
    with ThreadPoolExecutor(5) as ex:
        res = list(ex.map(run, jobs))
    for r, j in zip(res, jobs):
        r["cat"] = j[0]
    n = pd.concat(res, ignore_index=True)
    n["key"] = s.key.values[n.k]
    n.to_csv(DER / "neighbours.csv", index=False)
    print(len(n), n.groupby("cat").key.nunique().to_dict())
