"""Step 3, channel A: IRSA TAP upload join of hosts (pm >= 100 mas/yr) against catwise_2020.

Hosts are moved from the Gaia DR4 epoch (2017.5) to the CatWISE epoch (2015.4) before upload.
Radius = 10,000 au projected = 10 * parallax_mas arcsec, capped at 1200 arcsec.
Rows kept when CatWISE motion (arcsec/yr, converted to mas/yr) matches the host within
50 mas/yr + 20% of |host pm| per axis. --control shifts every host by +1 deg in Dec
(-1 deg above Dec +80) to measure chance alignments; host motions are kept.
IRSA quirks: comma-join syntax and upload columns renamed (hra/hdec), else "Invalid ADQL".
"""
from __future__ import annotations
import argparse, datetime as dt, json, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import pyvo
from astropy.table import Table
from comp_common import REPO, move_deg, GAIA_DR4_JYEAR, CATWISE_JYEAR

TAP = "https://irsa.ipac.caltech.edu/TAP"
HOST_PM_MIN_MAS_YR = 100.0
RADIUS_AU = 10000.0
RADIUS_CAP_ARCSEC = 1200.0
TOL_MAS_YR, TOL_FRAC = 50.0, 0.2
Q = f"""SELECT h.source_id AS host_source_id, c.source_id AS cw_source_id, c.source_name, c.ra, c.dec,
c.pmra, c.pmdec, c.sigpmra, c.sigpmdec, c.w1mpro, c.w1sigmpro, c.w2mpro, c.w2sigmpro, c.nb, c.na,
c.cc_flags, c.ab_flags, c.w1snr, c.w2snr, c.par_pm, c.par_pmsig
FROM TAP_UPLOAD.hosts AS h, catwise_2020 AS c
WHERE CONTAINS(POINT('ICRS',c.ra,c.dec), CIRCLE('ICRS',h.hra,h.hdec,h.hrad_deg))=1
AND c.pmra*1000 - h.hpmra < {TOL_MAS_YR}+{TOL_FRAC}*h.hpm_abs_ra AND h.hpmra - c.pmra*1000 < {TOL_MAS_YR}+{TOL_FRAC}*h.hpm_abs_ra
AND c.pmdec*1000 - h.hpmdec < {TOL_MAS_YR}+{TOL_FRAC}*h.hpm_abs_de AND h.hpmdec - c.pmdec*1000 < {TOL_MAS_YR}+{TOL_FRAC}*h.hpm_abs_de"""


def hosts_table(pix: int, control: bool) -> Table | None:
    f = REPO / f"data/raw/companions/gaia/hosts_{pix:03d}.parquet"
    h = pd.read_parquet(f)
    h = h[np.hypot(h.pmra, h.pmdec) >= HOST_PM_MIN_MAS_YR].copy()
    if h.empty:
        return None
    ra, dec = move_deg(h.ra, h.dec, h.pmra, h.pmdec, GAIA_DR4_JYEAR, CATWISE_JYEAR)
    if control:
        dec = np.where(dec > 80, dec - 1.0, dec + 1.0)
    t = Table({"source_id": h.source_id.values, "hra": ra, "hdec": dec,
               "hrad_deg": np.minimum(RADIUS_AU / 1000 * h.parallax.values, RADIUS_CAP_ARCSEC) / 3600.0,
               "hpmra": h.pmra.values, "hpmdec": h.pmdec.values,
               "hpm_abs_ra": np.abs(h.pmra.values), "hpm_abs_de": np.abs(h.pmdec.values)})
    return t


def run(pix: int, control: bool) -> str:
    kind = "control" if control else "pairs"
    outdir = REPO / "data/raw/companions/irsa"; outdir.mkdir(parents=True, exist_ok=True)
    out = outdir / f"{kind}_{pix:03d}.parquet"
    if out.exists():
        return "cached"
    t = hosts_table(pix, control)
    if t is None:
        pd.DataFrame().to_parquet(out); return "no hosts"
    err = ""
    for attempt in range(4):
        try:
            t0 = time.time()
            s = pyvo.dal.TAPService(TAP)
            j = s.submit_job(Q, uploads={"hosts": t}); j.run()
            j.wait(phases=["COMPLETED", "ERROR", "ABORTED"], timeout=3600)
            if j.phase == "COMPLETED":
                r = j.fetch_result().to_table().to_pandas()
                r.to_parquet(out)
                (outdir / f"{kind}_{pix:03d}.query.json").write_text(json.dumps({
                    "query": Q, "service": TAP, "n_hosts": len(t), "rows": len(r),
                    "utc": dt.datetime.now(dt.UTC).isoformat(), "seconds": round(time.time() - t0)}))
                try: j.delete()
                except Exception: pass
                return f"{len(t)} hosts {len(r)} rows {time.time()-t0:.0f}s"
            err = f"phase {j.phase}"
        except Exception as e:
            err = str(e)[:200]
        time.sleep(30 * (attempt + 1))
    return "FAILED " + err


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pix", default="0-767")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--control", action="store_true")
    ap.add_argument("--reverse", action="store_true")
    a = ap.parse_args()
    lo, hi = map(int, a.pix.split("-")) if "-" in a.pix else (int(a.pix), int(a.pix))
    pixs = list(range(lo, hi + 1))[::-1] if a.reverse else list(range(lo, hi + 1))
    with ThreadPoolExecutor(a.workers) as ex:
        for p, msg in zip(pixs, ex.map(lambda p: run(p, a.control), pixs)):
            print("control" if a.control else "pairs", p, msg, flush=True)


if __name__ == "__main__":
    main()
