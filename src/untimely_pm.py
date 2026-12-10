"""Step 3b (v4): re-measure motions of borderline sources from the unTimely catalogue.

unTimely (Meisner et al. 2023, AJ 165, 36) lists every source detected in each of
~16 single-epoch unWISE coadds (2010-2020). CatWISE fits motions on stacked images,
which is weakest for faint and slow movers; for those sources this step fits a
straight-line motion to the unTimely W1 and W2 positions instead (config untimely.bands;
early L dwarfs are brighter in W1, so W1 epochs add most of the signal for them).

Targets: pre-filtered sources inside the W2 limits that FAIL CatWISE's motion cuts
but move at least ut_target_pm_min_arcsec_yr. The same sources are re-measured for
every setting of the other cuts, so tuning never changes what is downloaded.

Data: one gzip FITS file per coadd tile, band and epoch at archives.untimely_url
(<3 chars>/<coadd_id>/<coadd_id>_w<band>_eNNN.cat.fits.gz, ~4 MB each). The CatWISE
source_id starts with the same coadd_id. Each file is read once, the detections
within ut_cache_radius_arcsec of ANY pre-filtered source in the tile are cached in
data/raw/untimely/ (with URL and timestamp), and the download is discarded.

Units: unTimely ra/dec in degrees, dx/dy in unWISE pixels (2.75 arcsec), MJDMEAN in
days. CatWISE positions are at MJD 57170 and motions in arcsec/yr. Fitted motions are
written in arcsec/yr.

Output: data/derived/<field>/untimely_pm.parquet, one row per target:
  source_id, ut_pmra_arcsec_yr, ut_pmdec_arcsec_yr, ut_pm_arcsec_yr,
  ut_sig_pm_arcsec_yr, ut_pm_snr, ut_n_epochs (epoch-band detections), ut_baseline_yr, ut_chi2_red
"""
from __future__ import annotations

import datetime as dt
import gzip
import io
import json
import os
import re
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

import common as C
from select_candidates import add_derived

UNWISE_PIX_ARCSEC = 2.75
DAYS_PER_YEAR = 365.25
KEEP_COLS = ["ra", "dec", "dx", "dy", "flux", "dflux", "qf", "flags_unwise", "primary", "MJDMEAN"]


def targets(xm: pd.DataFrame, cuts: dict, ut: dict) -> pd.DataFrame:
    """Sources CatWISE measures too weakly but that might be real movers."""
    df = add_derived(xm, cuts)
    fails_pm = (df["pm_arcsec_yr"] < cuts["pm_min_arcsec_yr"]) | (df["pm_snr"] < cuts["pm_snr_min"])
    m = (fails_pm & (df["pm_arcsec_yr"] >= ut["target_pm_min_arcsec_yr"])
         & (df["w2mpro"] <= cuts["w2_max"]) & (df["w2mpro"] >= cuts["w2_min"])
         & (df["w2snr"] >= cuts["w2snr_min"]))
    return df[m]


def red_targets(xm: pd.DataFrame, red: dict, done_ids) -> pd.DataFrame:
    """v5: every red source to red.w2_max, whatever CatWISE says about its motion."""
    w1w2 = xm["w1mpro"] - xm["w2mpro"]
    m = ((w1w2 >= red["w1w2_min"]) | xm["w1mpro"].isna()) & (xm["w2mpro"] <= red["w2_max"])
    m &= xm["w2snr"] >= red.get("w2snr_min", 0)
    return xm[m & ~xm["source_id"].isin(done_ids)]


def cached_tile_red(base: str, tile: str, files: list[str], anchors: pd.DataFrame, radius_arcsec: float) -> pd.DataFrame:
    """All epoch files of one tile, detections near the red anchors, one cache file per tile."""
    d = C.raw_dir("untimely_red")
    pq, meta = d / f"{tile}.parquet", d / f"{tile}.json"
    if pq.exists() and meta.exists():
        return pd.read_parquet(pq)
    if os.environ.get("BM_OFFLINE") == "1":
        raise RuntimeError(f"Offline and no cache for untimely_red/{tile}")
    import requests
    from astropy.io import fits
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    ca = SkyCoord(anchors["ra_deg"].to_numpy(float) * u.deg, anchors["dec_deg"].to_numpy(float) * u.deg)
    parts, n_in = [], 0
    for fname in files:
        url = f"{base}/{tile[:3]}/{tile}/{fname}"
        for attempt in range(4):
            try:
                r = requests.get(url, timeout=300)
                r.raise_for_status()
                break
            except Exception:
                if attempt == 3:
                    raise
        with fits.open(io.BytesIO(gzip.decompress(r.content))) as h:
            t = h[1].data
            cat = pd.DataFrame({c: np.asarray(t[c]).astype(np.float64) for c in KEEP_COLS})
        n_in += len(cat)
        cat = cat.rename(columns={"MJDMEAN": "mjd"})
        cat["band"] = 1 if "_w1_" in fname else 2
        if len(cat) and len(anchors):
            cd = SkyCoord(cat["ra"].to_numpy() * u.deg, cat["dec"].to_numpy() * u.deg)
            i_det, _, _, _ = ca.search_around_sky(cd, radius_arcsec * u.arcsec)
            # lean cache (disk): position in float64, the rest float32
            parts.append(cat.iloc[np.unique(i_det)][["ra", "dec", "dx", "dy", "flux", "flags_unwise", "mjd", "band"]]
                         .astype({"dx": "float32", "dy": "float32", "flux": "float32",
                                  "flags_unwise": "float32", "band": "int8"}))
    out = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=KEEP_COLS + ["band"])
    out.to_parquet(pq, index=False)
    meta.write_text(json.dumps({
        "query": f"GET {base}/{tile[:3]}/{tile}/ files {files}; keep detections within {radius_arcsec} arcsec "
                 f"of {len(anchors)} red CatWISE sources of tile {tile}",
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "rows": int(len(out)), "rows_in_files": int(n_in),
    }, indent=2))
    return out


def tile_epoch_files(base: str, tile: str, bands=(2,)) -> list[str]:
    import requests
    url = f"{base}/{tile[:3]}/{tile}/"
    r = requests.get(url, timeout=120)
    r.raise_for_status()
    bre = "[" + "".join(str(b) for b in bands) + "]"
    return sorted(set(re.findall(rf'href="({tile}_w{bre}_e\d+\.cat\.fits\.gz)"', r.text)))


def cached_epoch(base: str, tile: str, fname: str, anchors: pd.DataFrame, radius_arcsec: float) -> pd.DataFrame:
    """Detections near any anchor in one tile-epoch file; downloaded at most once."""
    d = C.raw_dir("untimely")
    stem = fname.replace(".cat.fits.gz", "")
    pq, meta = d / f"{stem}.parquet", d / f"{stem}.json"
    if pq.exists() and meta.exists():
        out = pd.read_parquet(pq)
        if "band" not in out:  # caches written before W1 support were W2 only
            out["band"] = 1 if "_w1_" in fname else 2
        return out
    if os.environ.get("BM_OFFLINE") == "1":
        raise RuntimeError(f"Offline and no cache for untimely/{stem}")
    import requests
    from astropy.io import fits
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    url = f"{base}/{tile[:3]}/{tile}/{fname}"
    for attempt in range(4):
        try:
            r = requests.get(url, timeout=300)
            r.raise_for_status()
            break
        except Exception:
            if attempt == 3:
                raise
    with fits.open(io.BytesIO(gzip.decompress(r.content))) as h:
        t = h[1].data
        cat = pd.DataFrame({c: np.asarray(t[c]).astype(np.float64) for c in KEEP_COLS})
    cat = cat.rename(columns={"MJDMEAN": "mjd"})
    cat["band"] = 1 if "_w1_" in fname else 2
    keep = np.zeros(len(cat), bool)
    if len(cat) and len(anchors):
        cd = SkyCoord(cat["ra"].to_numpy() * u.deg, cat["dec"].to_numpy() * u.deg)
        ca = SkyCoord(anchors["ra_deg"].to_numpy(float) * u.deg, anchors["dec_deg"].to_numpy(float) * u.deg)
        i_det, _, _, _ = ca.search_around_sky(cd, radius_arcsec * u.arcsec)
        keep[i_det] = True
    out = cat[keep].reset_index(drop=True)
    out.to_parquet(pq, index=False)
    meta.write_text(json.dumps({
        "query": f"GET {url}; keep detections within {radius_arcsec} arcsec of {len(anchors)} "
                 f"pre-filtered CatWISE sources of tile {tile}",
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "rows": int(len(out)), "rows_in_file": int(len(cat)),
    }, indent=2))
    return out


def fit_motion(src: pd.Series, det: pd.DataFrame, ut: dict) -> dict:
    """Weighted straight-line fit of offset vs time, per axis, in arcsec and years.

    Per epoch, the detection nearest the position predicted from CatWISE (MJD 57170 +
    CatWISE motion) within match_radius_arcsec is used. Errors per axis are the
    crowdsource dx/dy (pixels -> arcsec) with an added floor, scaled up by
    sqrt(reduced chi2) when the scatter is larger than the errors claim.
    """
    nan = dict(ut_pmra_arcsec_yr=np.nan, ut_pmdec_arcsec_yr=np.nan, ut_pm_arcsec_yr=np.nan,
               ut_sig_pm_arcsec_yr=np.nan, ut_pm_snr=np.nan, ut_n_epochs=0, ut_baseline_yr=np.nan,
               ut_chi2_red=np.nan)
    if not len(det):
        return nan
    dec0 = np.deg2rad(src["dec_deg"])
    t_yr = (det["mjd"].to_numpy() - 57170.0) / DAYS_PER_YEAR
    x = (det["ra"].to_numpy() - src["ra_deg"]) * np.cos(dec0) * 3600.0
    x = np.where(x > 180 * 3600 * np.cos(dec0), x - 360 * 3600 * np.cos(dec0), x)  # RA wrap
    y = (det["dec"].to_numpy() - src["dec_deg"]) * 3600.0
    px = x - src["pmra_arcsec_yr"] * t_yr
    py = y - src["pmdec_arcsec_yr"] * t_yr
    r = np.hypot(px, py)
    ok = (r <= ut["match_radius_arcsec"]) & (det["flags_unwise"].to_numpy() == 0)
    if not ok.any():
        return nan
    band = det["band"].to_numpy() if "band" in det else np.full(len(det), 2)
    sel = pd.DataFrame({"mjd": det["mjd"].to_numpy()[ok], "band": band[ok], "r": r[ok], "i": np.where(ok)[0]})
    sel = sel.sort_values("r").drop_duplicates(["mjd", "band"])  # nearest per epoch and band
    i = sel["i"].to_numpy()
    if len(i) < ut["min_epochs"]:
        return dict(nan, ut_n_epochs=int(len(i)))
    t, xx, yy = t_yr[i], x[i], y[i]
    floor = ut["pos_floor_arcsec"]
    sx = np.hypot(det["dx"].to_numpy()[i] * UNWISE_PIX_ARCSEC, floor)
    sy = np.hypot(det["dy"].to_numpy()[i] * UNWISE_PIX_ARCSEC, floor)

    def wfit(v, s):
        w = 1.0 / s ** 2
        A = np.vstack([np.ones_like(t), t]).T
        cov = np.linalg.inv(A.T @ (A * w[:, None]))
        p = cov @ (A.T @ (w * v))
        chi2 = float(np.sum(w * (v - A @ p) ** 2))
        return p[1], cov[1, 1], chi2

    mx, vx, cx = wfit(xx, sx)
    my, vy, cy = wfit(yy, sy)
    dof = 2 * len(i) - 4  # W1 and W2 share one position and motion
    chi2_red = (cx + cy) / dof if dof > 0 else np.nan
    scale = max(1.0, chi2_red) if np.isfinite(chi2_red) else 1.0
    sig_ra, sig_dec = np.sqrt(vx * scale), np.sqrt(vy * scale)
    pm = float(np.hypot(mx, my))
    sig = float(C.total_pm_error(mx, my, sig_ra, sig_dec))
    return dict(ut_pmra_arcsec_yr=mx, ut_pmdec_arcsec_yr=my, ut_pm_arcsec_yr=pm, ut_sig_pm_arcsec_yr=sig,
                ut_pm_snr=pm / sig if sig > 0 else np.nan, ut_n_epochs=int(len(i)),
                ut_baseline_yr=float(t.max() - t.min()), ut_chi2_red=chi2_red)


def main() -> None:
    p = C.field_arg_parser(__doc__.splitlines()[0])
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--red", action="store_true", help="v5: every red source (untimely.red), W2 epochs")
    args = p.parse_args()
    cfg = C.load_pipeline_config()
    ut = cfg["untimely"]
    field = C.get_field(args.field)
    C.guard_test_field(field)
    d = C.derived_dir(field["name"])
    if args.red:
        return main_red(cfg, ut, d, args.workers)
    xm = pd.read_parquet(d / "catwise.parquet")  # targets need no Gaia: runs beside crossmatch
    tg = targets(xm, cfg["cuts"], ut)
    xm["tile"] = xm["source_id"].astype(str).str[:8]
    tg = tg.assign(tile=tg["source_id"].astype(str).str[:8])
    tiles = sorted(tg["tile"].unique())
    print(f"{len(tg)} targets in {len(tiles)} unTimely tiles", flush=True)
    base = cfg["archives"]["untimely_url"].rstrip("/")

    def do_tile(tile: str) -> pd.DataFrame:
        files = tile_epoch_files(base, tile, ut.get("bands", [2]))
        anchors = xm[xm["tile"] == tile]
        parts = [cached_epoch(base, tile, f, anchors, ut["cache_radius_arcsec"]) for f in files]
        det = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=KEEP_COLS)
        rows = []
        for _, s in tg[tg["tile"] == tile].iterrows():
            # cheap pre-cut to this source's neighbourhood before the fit
            near = det[(np.abs(det["dec"] - s["dec_deg"]) < ut["cache_radius_arcsec"] / 3600.0)]
            rows.append(dict(source_id=s["source_id"], **fit_motion(s, near, ut)))
        return pd.DataFrame(rows)

    out = []
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        for k, res in enumerate(ex.map(do_tile, tiles)):
            out.append(res)
            print(f"  tile {k + 1}/{len(tiles)} done", flush=True)
    res = pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=["source_id"])
    res.to_parquet(d / "untimely_pm.parquet", index=False)
    ok = res["ut_n_epochs"] >= ut["min_epochs"]
    print(f"wrote {d / 'untimely_pm.parquet'}: {int(ok.sum())}/{len(res)} fitted; "
          f"{int((ok & (res['ut_pm_arcsec_yr'] >= cfg['cuts']['pm_min_arcsec_yr'])).sum())} with motion >= cut")


def main_red(cfg: dict, ut: dict, d, workers: int) -> None:
    """Red sources (main pre-filter and catwise_red.parquet) not already fitted by the main step."""
    red = ut["red"]
    xm = pd.concat([pd.read_parquet(d / "catwise.parquet"), pd.read_parquet(d / "catwise_red.parquet")],
                   ignore_index=True)
    done = pd.read_parquet(d / "untimely_pm.parquet", columns=["source_id"])["source_id"] \
        if (d / "untimely_pm.parquet").exists() else []
    tg = red_targets(xm, red, set(done))
    tg = tg.assign(tile=tg["source_id"].astype(str).str[:8])
    tiles = sorted(tg["tile"].unique())
    print(f"{len(tg)} red targets in {len(tiles)} unTimely tiles", flush=True)
    base = cfg["archives"]["untimely_url"].rstrip("/")
    ut_fit = dict(ut, min_epochs=red.get("min_epochs", ut["min_epochs"]))

    def do_tile(tile: str) -> pd.DataFrame:
        files = tile_epoch_files(base, tile, red["bands"])
        anchors = tg[tg["tile"] == tile]
        det = cached_tile_red(base, tile, files, anchors, red["cache_radius_arcsec"])
        det = det.sort_values("dec").reset_index(drop=True)
        dec_arr = det["dec"].to_numpy()
        rows = []
        w = red["cache_radius_arcsec"] / 3600.0
        for _, s in anchors.iterrows():
            lo, hi = np.searchsorted(dec_arr, [s["dec_deg"] - w, s["dec_deg"] + w])
            rows.append(dict(source_id=s["source_id"], **fit_motion(s, det.iloc[lo:hi], ut_fit)))
        return pd.DataFrame(rows)

    out = []
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for k, res in enumerate(ex.map(do_tile, tiles)):
            out.append(res)
            if (k + 1) % 10 == 0 or k + 1 == len(tiles):
                print(f"  tile {k + 1}/{len(tiles)} done", flush=True)
    res = pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=["source_id"])
    res.to_parquet(d / "untimely_red.parquet", index=False)
    ok = res["ut_n_epochs"] >= ut_fit["min_epochs"]
    print(f"wrote {d / 'untimely_red.parquet'}: {int(ok.sum())}/{len(res)} fitted; "
          f"{int((ok & (res['ut_pm_arcsec_yr'] >= cfg['cuts']['pm_min_arcsec_yr'])).sum())} with motion >= cut")


if __name__ == "__main__":
    main()
