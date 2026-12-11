"""Step 1 of the wide-companion search: pull Gaia DR4 hosts and the co-mover pool
per HEALPix level-3 pixel (source_id range), caching each result with its query.

hosts:  parallax > 10 mas, parallax_over_error > 10
pool:   total pm >= 30 mas/yr and (no parallax or parallax > 3 mas); used for
        channel B (Gaia pairs) and to identify Gaia counterparts of CatWISE rows.
The Gaia archive aborts every job at 60 s, so one query per pixel per kind.
"""
from __future__ import annotations
import argparse, datetime as dt, io, json, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd
import requests

SYNC = "https://gea.esac.esa.int/tap-server/tap/sync"
STEP = 2**35 * 4**9  # source_id span of one level-3 pixel
COLS = ("source_id, ra, dec, parallax, parallax_error, pmra, pmdec, pmra_error, pmdec_error, "
        "phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, ruwe")
WHERE = {
    "hosts": "parallax > 10 AND parallax_over_error > 10",
    "pool": "pmra*pmra + pmdec*pmdec >= 900 AND (parallax IS NULL OR parallax > 3)",
}
REPO = Path(__file__).resolve().parents[2]


def query(kind: str, pix: int) -> str:
    lo, hi = pix * STEP, (pix + 1) * STEP
    return (f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE source_id >= {lo} AND source_id < {hi} "
            f"AND {WHERE[kind]}")


def pull(kind: str, pix: int, outdir: Path) -> str:
    out = outdir / f"{kind}_{pix:03d}.parquet"
    if out.exists():
        return "cached"
    q = query(kind, pix)
    for attempt in range(5):
        try:
            t0 = time.time()
            r = requests.post(SYNC, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                          "QUERY": q}, timeout=180)
            if r.status_code == 200 and r.text.startswith("source_id"):
                df = pd.read_csv(io.StringIO(r.text))
                df.to_parquet(out)
                (outdir / f"{kind}_{pix:03d}.query.json").write_text(json.dumps(
                    {"query": q, "service": SYNC, "utc": dt.datetime.now(dt.UTC).isoformat(),
                     "rows": len(df), "seconds": round(time.time() - t0, 1)}))
                return f"{len(df)} rows {time.time()-t0:.0f}s"
            err = r.text[:300]
        except Exception as e:  # network
            err = str(e)
        time.sleep(10 * (attempt + 1))
    return f"FAILED {err}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kind", choices=list(WHERE), required=True)
    ap.add_argument("--pix", default="0-767", help="range a-b or comma list")
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    if "-" in a.pix:
        lo, hi = map(int, a.pix.split("-")); pixs = range(lo, hi + 1)
    else:
        pixs = [int(x) for x in a.pix.split(",")]
    outdir = REPO / "data" / "raw" / "companions" / "gaia"
    outdir.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(a.workers) as ex:
        for p, msg in zip(pixs, ex.map(lambda p: pull(a.kind, p, outdir), pixs)):
            print(a.kind, p, msg, flush=True)


if __name__ == "__main__":
    main()
