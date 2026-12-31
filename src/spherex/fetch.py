"""Download a small detector cutout of every SPHEREx DR1 + QR3 image that covers each object.

Only the byte ranges for the cutout are read (public S3 bucket, no credentials).
Output per object: data/raw/spherex/cutouts/<key>.npz (cached; delete to refetch). Pixel positions of
neighbours are recovered later from (xc, yc) at the reference point and the local Jacobian.
"""
import csv
import io
import json
import os
import sys
import time
import urllib.request
import warnings
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

os.environ.setdefault("OMP_NUM_THREADS", "1")
warnings.filterwarnings("ignore")
REPO = Path(__file__).resolve().parents[2]
RAW = REPO / "data/raw/spherex"
CUT = RAW / "cutouts"
COLLECTIONS = ("spherex_dr1", "spherex_qr3")  # DR1 = reprocessed first year, QR3 = later data; no overlap
HALF = 10
BUCKET = "nasa-irsa-spherex/"


def image_list(ra, dec):
    rows = []
    for c in COLLECTIONS:
        url = (f"https://irsa.ipac.caltech.edu/SIA?COLLECTION={c}&POS=circle+{ra:.6f}+{dec:+.6f}+0.0003"
               "&RESPONSEFORMAT=CSV&MAXREC=5000").replace("+-", "%20-").replace("++", "%20%2B")
        for attempt in range(5):
            try:
                txt = urllib.request.urlopen(url, timeout=60).read().decode()
                break
            except Exception:
                time.sleep(3 * (attempt + 1))
        else:
            raise RuntimeError("SIA failed " + url)
        got = list(csv.DictReader(io.StringIO(txt)))
        assert len(got) < 5000, "row cap hit"
        rows += [r for r in got if r["obs_intent"] == "science" and r["dataproduct_subtype"] == "science"]
    return rows


def one_image(row, ra0, dec0, ep0, pmra, pmdec):
    import s3fs
    from astropy.io import fits
    from astropy.wcs import WCS

    key = row["access_url"].split("ibe/data/spherex/")[1]
    fs = s3fs.S3FileSystem(anon=True)
    for attempt in range(4):
        try:
            with fs.open(BUCKET + key, "rb", block_size=2 ** 17, cache_type="bytes") as f, fits.open(f, lazy_load_hdus=True) as h:
                hd = h[1].header
                w = WCS(hd, naxis=2)
                mjd = hd["MJD-AVG"]
                dt = 2000 + (mjd - 51544.5) / 365.25 - ep0
                dec = dec0 + pmdec * dt / 3.6e6
                ra = ra0 + pmra * dt / 3.6e6 / np.cos(np.radians(dec0))
                e = 20 / 3600
                x, y = w.all_world2pix([ra, ra + e / np.cos(np.radians(dec)), ra], [dec, dec, dec + e], 0)
                ix, iy = int(round(x[0])), int(round(y[0]))
                if not (HALF <= ix < 2040 - HALF and HALF <= iy < 2040 - HALF):
                    return None  # too close to the detector edge
                sl = (slice(iy - HALF, iy + HALF + 1), slice(ix - HALF, ix + HALF + 1))
                img, flg, var = h[1].section[sl], h[2].section[sl], h[3].section[sl]
                t = h["WCS-WAVE"].data
                X, Y, V = (np.asarray(t[c][0], float) for c in ("X", "Y", "VALUES"))
                i = np.clip(np.searchsorted(X, x[0] + 1) - 1, 0, len(X) - 2)
                j = np.clip(np.searchsorted(Y, y[0] + 1) - 1, 0, len(Y) - 2)
                fx, fy = (x[0] + 1 - X[i]) / (X[i + 1] - X[i]), (y[0] + 1 - Y[j]) / (Y[j + 1] - Y[j])
                wv = ((1 - fy) * ((1 - fx) * V[j, i] + fx * V[j, i + 1]) + fy * ((1 - fx) * V[j + 1, i] + fx * V[j + 1, i + 1]))
                return dict(img=np.asarray(img, "f4"), flg=np.asarray(flg, "i4"), var=np.asarray(var, "f4"),
                            x0=ix - HALF, y0=iy - HALF, xc=x[0], yc=y[0], ra=ra, dec=dec, mjd=mjd,
                            jac=np.array([[x[1] - x[0], x[2] - x[0]], [y[1] - y[0], y[2] - y[0]]]) / 20,  # px per arcsec E, N
                            wave=wv[0], band=wv[1], det=hd["DETECTOR"], finast=hd.get("FINAST", -1),
                            dqa=hd.get("L2DQAFLG", ""), omega=hd["OMEGA_MEDIAN"], psf_fwhm=hd.get("PSF_FWHM", np.nan),
                            coll=row["obs_collection"], obsid=hd["OBSID"])
        except Exception as ex:
            err = ex
            time.sleep(1.5 * (attempt + 1))
    return f"FAIL {key} {type(err).__name__} {err}"


def one_target(s):
    path = CUT / f"{s['key']}.npz"
    if path.exists():
        return s["key"], "cached"
    t = time.time()
    dt = 2025.9 - s["ref_epoch_jyear"]
    d = s["dec_deg"] + s["pmdec_mas_yr"] * dt / 3.6e6
    r = s["ra_deg"] + s["pmra_mas_yr"] * dt / 3.6e6 / np.cos(np.radians(s["dec_deg"]))
    rows = image_list(r, d)
    with ThreadPoolExecutor(20) as ex:
        res = list(ex.map(lambda q: one_image(q, s["ra_deg"], s["dec_deg"], s["ref_epoch_jyear"], s["pmra_mas_yr"], s["pmdec_mas_yr"]), rows))
    fail = [x for x in res if isinstance(x, str)]
    good = [x for x in res if isinstance(x, dict)]
    if len(fail) > 0.05 * max(len(rows), 1):
        return s["key"], f"TOO MANY FAILURES {len(fail)}/{len(rows)} {fail[0]}"
    np.savez_compressed(path.with_suffix(".tmp.npz"), **{k: np.array([g[k] for g in good]) for k in good[0]})
    path.with_suffix(".tmp.npz").rename(path)
    path.with_suffix(".json").write_text(json.dumps({"collections": COLLECTIONS, "n_listed": len(rows), "n_used": len(good),
        "failed": fail, "utc": time.strftime("%FT%TZ", time.gmtime())}))
    return s["key"], f"{len(good)}/{len(rows)} images, {len(fail)} failed, {time.time() - t:.0f}s"


if __name__ == "__main__":
    CUT.mkdir(parents=True, exist_ok=True)
    S = pd.read_csv(REPO / "data/derived/spherex/sample_astrom.csv")
    S = S.iloc[S.role.map({"template": 0, "validation": 1}).fillna(2).argsort(kind="stable")]
    if len(sys.argv) > 1:
        S = S[S.key.isin(sys.argv[1:])]
    with ProcessPoolExecutor(4) as ex:
        for k, msg in ex.map(one_target, S.to_dict("records")):
            print(k, msg, flush=True)
