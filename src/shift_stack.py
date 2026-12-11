"""v5 trial: shift-and-stack of single WISE exposures to find faint fast movers.

Idea (as in recent searches for faint solar-system and nearby objects): a source too
faint to see in any single WISE visit can still be found by (1) building one image per
visit, (2) subtracting a static-sky template (the median over visits), which removes
everything that does not move, and (3) shifting each visit's difference image back along
a trial motion and adding them up. Along the right motion the mover's flux adds
coherently; everything else averages down.

This only helps objects that move by more than about one PSF (W2 FWHM ~6.4") over the
14-year baseline, i.e. motions >~ 0.3"/yr. Slower movers are mostly absorbed into the
static template; catalogue astrometry (CatWISE, unTimely) is the right tool for them.

Data: WISE/NEOWISE single-exposure (L1b) frames from IRSA's IBE, cut out around a target:
  allsky/4band_p1bm_frm (2010 cryogenic) and neowiser/p1bm_frm (2013-2024).
Each cutout is cached in data/raw/l1b/ with its URL and timestamp; a frame is never
downloaded twice.

Units: images are scaled to a common photometric zero point of 22.5 mag (flux in
"nanomaggy-like" units: flux = DN * 10**(-0.4*(MAGZP - 22.5))). Motions are arcsec/yr,
positions degrees, times MJD.
"""
from __future__ import annotations

import datetime as dt
import io
import json
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass

import numpy as np
import pandas as pd

import common as C

IBE = "https://irsa.ipac.caltech.edu/ibe"
TABLES = {"allsky": "wise/allsky/4band_p1bm_frm", "neowiser": "wise/neowiser/p1bm_frm"}
ZP = 22.5
W2_FWHM_ARCSEC = 6.4
DAYS_PER_YEAR = 365.25


# ------------------------------------------------------------------ frame index + cutouts

def frame_index(ra: float, dec: float, band: int = 2) -> pd.DataFrame:
    """All single exposures covering (ra, dec) in one band, from both surveys (cached)."""
    from astropy.io import ascii
    import requests
    parts = []
    for survey, table in TABLES.items():
        q = f"{IBE}/search/{table}?POS={ra:.6f},{dec:.6f}&INTERSECT=COVERS"

        def run(q=q):
            for attempt in range(4):
                r = requests.get(q, timeout=300)
                if r.status_code == 200 and r.text.lstrip().startswith("\\"):
                    break
                time.sleep(5 * (attempt + 1))
            t = ascii.read(r.text, format="ipac")
            df = t.to_pandas()
            return df[["scan_id", "frame_num", "band", "mjd_obs", "magzp", "qual_frame"]].assign(survey=survey)

        parts.append(C.cached_query("l1b_index", q, run))
    df = pd.concat(parts, ignore_index=True)
    return df[df["band"] == band].reset_index(drop=True)


def frame_url(row, ra: float, dec: float, size_arcsec: float) -> str:
    sid = str(row["scan_id"])
    grp = sid[-2:]  # scangrp = last two characters of scan_id
    fn = int(row["frame_num"])
    table = TABLES[row["survey"]]
    return (f"{IBE}/data/{table}/{grp}/{sid}/{fn:03d}/{sid}{fn:03d}-w{int(row['band'])}-int-1b.fits"
            f"?center={ra:.6f},{dec:.6f}&size={size_arcsec:.0f}arcsec")


def get_cutout(row, ra: float, dec: float, size_arcsec: float):
    """(image, header) of one frame cutout, cached as .npz + .json."""
    from astropy.io import fits
    import requests
    d = C.raw_dir("l1b")
    stem = f"{row['survey']}_{row['scan_id']}_{int(row['frame_num']):03d}_w{int(row['band'])}_{ra:.5f}_{dec:+.5f}_{size_arcsec:.0f}"
    npz, meta = d / f"{stem}.npz", d / f"{stem}.json"
    if npz.exists() and meta.exists():
        z = np.load(npz, allow_pickle=False)
        return z["img"], fits.Header.fromstring(str(z["hdr"]))
    url = frame_url(row, ra, dec, size_arcsec)
    for attempt in range(6):
        try:
            r = requests.get(url, timeout=120)
            if r.status_code == 200:
                break
        except Exception:
            pass
        time.sleep(2 * (attempt + 1))
    else:
        return None, None
    try:
        raw = r.content
        if raw[:2] == b"\x1f\x8b":  # IBE serves cutouts gzipped
            import gzip
            raw = gzip.decompress(raw)
        with fits.open(io.BytesIO(raw)) as h:
            img = h[0].data.astype(np.float32)
            hdr = h[0].header
    except Exception:
        return None, None
    np.savez_compressed(npz, img=img, hdr=np.array(hdr.tostring()))
    meta.write_text(json.dumps({"query": f"GET {url}",
                                "timestamp_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")}))
    return img, hdr


# ------------------------------------------------------------------ epochs

@dataclass
class Epochs:
    mjd: np.ndarray        # (E,) mean MJD per visit
    img: np.ndarray        # (E, N, N) visit images on the common grid, flux at ZP 22.5
    sig: np.ndarray        # (E,) per-pixel noise of each visit image
    nframes: np.ndarray    # (E,)
    pix_arcsec: float
    ra0: float
    dec0: float
    frame_mjd: list | None = None  # per visit: MJDs of the frames that went into it


def resample(img, hdr, ra0, dec0, n, pix_arcsec):
    """Bilinear resample of one frame onto an n x n tangent grid centred on (ra0, dec0)."""
    from astropy.wcs import WCS
    from scipy.ndimage import map_coordinates
    w = WCS(hdr)
    c = (np.arange(n) - (n - 1) / 2) * pix_arcsec / 3600.0
    xx, yy = np.meshgrid(c, c)  # xx: east offset (deg), yy: north offset (deg)
    dec = dec0 + yy
    ra = ra0 + xx / np.cos(np.deg2rad(dec0))
    px, py = w.all_world2pix(ra.ravel(), dec.ravel(), 0)
    out = map_coordinates(img, [py, px], order=1, mode="constant", cval=np.nan)
    return out.reshape(n, n)


def build_epochs(ra0: float, dec0: float, band: int = 2, size_arcsec: float = 120.0,
                 pix_arcsec: float = 1.375, min_qual: int = 5, workers: int = 4,
                 inject: list[dict] | None = None) -> Epochs:
    """One background-subtracted, zero-point-matched image per visit (gap > 30 d).

    inject: optional fake movers [{ra, dec (at MJD 57170), pmra, pmdec (arcsec/yr), mag}],
    added to every frame before resampling, as Gaussian PSFs (an approximation of the
    WISE PSF; noted as a caveat of the trial).
    """
    idx = frame_index(ra0, dec0, band)
    idx = idx[idx["qual_frame"] >= min_qual].reset_index(drop=True)
    with ThreadPoolExecutor(workers) as ex:
        cut = list(ex.map(lambda r: get_cutout(r, ra0, dec0, size_arcsec), [r for _, r in idx.iterrows()]))
    n = int(size_arcsec * 0.8 / pix_arcsec) // 2 * 2 + 1  # stay inside the cutout edges
    frames, mjds = [], []
    for (img, hdr), (_, r) in zip(cut, idx.iterrows()):
        if img is None or not np.isfinite(img).any():
            continue
        scale = 10 ** (-0.4 * (float(r["magzp"]) - ZP))
        im = (img - np.nanmedian(img)) * scale
        if inject:
            im = im + render_fakes(hdr, im.shape, inject, float(r["mjd_obs"]), float(r["magzp"]), scale)
        frames.append(resample(im, hdr, ra0, dec0, n, pix_arcsec))
        mjds.append(float(r["mjd_obs"]))
    mjds = np.array(mjds)
    order = np.argsort(mjds)
    mjds = mjds[order]
    frames = np.array(frames)[order]
    groups = np.concatenate([[0], np.cumsum(np.diff(mjds) > 30)])
    E = groups.max() + 1
    img = np.zeros((E, n, n), np.float32)
    sig = np.zeros(E)
    mj = np.zeros(E)
    nf = np.zeros(E, int)
    for e in range(E):
        g = frames[groups == e]
        with np.errstate(all="ignore"):
            med = np.nanmedian(g, axis=0)
            mad = np.nanmedian(np.abs(g - med), axis=0) * 1.4826
            clip = np.where(np.abs(g - med) > 4 * np.maximum(mad, 1e-6), np.nan, g)
            img[e] = np.nan_to_num(np.nanmean(clip, axis=0))
        mj[e] = mjds[groups == e].mean()
        nf[e] = len(g)
        resid = img[e] - np.median(img[e])
        sig[e] = 1.4826 * np.median(np.abs(resid - np.median(resid)))
    fm = [mjds[groups == e] for e in range(E)]
    return Epochs(mj, img, sig, nf, pix_arcsec, ra0, dec0, fm)


def inject_epochs(ep: Epochs, fakes: list[dict]) -> Epochs:
    """Fast fake injection on the common grid: each visit image gets the mean of the fake's
    Gaussian PSF rendered at every one of its frame times. Equivalent to injecting into
    the frames before resampling (resampling and averaging are linear), except for the
    outlier clipping, which a faint fake does not trigger."""
    E, n, _ = ep.img.shape
    c = (np.arange(n) - (n - 1) / 2) * ep.pix_arcsec
    xx, yy = np.meshgrid(c, c)
    s = W2_FWHM_ARCSEC / 2.3548
    img = ep.img.copy()
    for e in range(E):
        acc = np.zeros((n, n))
        for mjd in ep.frame_mjd[e]:
            t = (mjd - 57170.0) / DAYS_PER_YEAR
            for f in fakes:
                x = f["dx_arcsec"] + f["pmra"] * t
                y = f["dy_arcsec"] + f["pmdec"] * t
                flux = 10 ** (-0.4 * (f["mag"] - ZP))
                # flux per output pixel (pix_arcsec^2 of a Gaussian with total flux 'flux');
                # the frames were resampled per pixel, so the grid holds surface brightness
                # in units of flux per original 2.75" pixel
                # 0.8: calibrated against frame-level injection (build_epochs(inject=...)),
                # which loses ~20% of peak S/N to the bilinear resampling of each frame
                acc += 0.8 * flux * (2.75 ** 2) / (2 * np.pi * s ** 2) * np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * s ** 2))
        img[e] += acc / len(ep.frame_mjd[e])
    return Epochs(ep.mjd, img, ep.sig, ep.nframes, ep.pix_arcsec, ep.ra0, ep.dec0, ep.frame_mjd)


def render_fakes(hdr, shape, fakes, mjd, magzp, scale):
    """Gaussian PSFs (W2 FWHM) for fake movers, in the frame's own pixels, flux at ZP 22.5."""
    from astropy.wcs import WCS
    w = WCS(hdr)
    out = np.zeros(shape, np.float32)
    yy, xx = np.indices(shape)
    pix = abs(hdr.get("CDELT1", hdr.get("CD1_1", 2.75 / 3600))) * 3600 or 2.75
    s = W2_FWHM_ARCSEC / 2.3548 / pix
    t = (mjd - 57170.0) / DAYS_PER_YEAR
    for f in fakes:
        dec = f["dec"] + f["pmdec"] * t / 3600.0
        ra = f["ra"] + f["pmra"] * t / 3600.0 / np.cos(np.deg2rad(f["dec"]))
        x, y = w.all_world2pix([ra], [dec], 0)
        flux = 10 ** (-0.4 * (f["mag"] - ZP))  # total flux at ZP 22.5
        out += (flux / (2 * np.pi * s ** 2) * np.exp(-((xx - x[0]) ** 2 + (yy - y[0]) ** 2) / (2 * s ** 2))).astype(np.float32)
    return out


# ------------------------------------------------------------------ shift and stack

def stack_snr(ep: Epochs, mx: float, my: float, t0_mjd: float = 57170.0) -> np.ndarray:
    """S/N map of the static-subtracted stack for one trial motion (arcsec/yr)."""
    from scipy.ndimage import gaussian_filter, shift as nd_shift
    E, n, _ = ep.img.shape
    diff = ep.img - np.median(ep.img, axis=0)
    w = 1.0 / np.maximum(ep.sig, 1e-9) ** 2
    t_yr = (ep.mjd - t0_mjd) / DAYS_PER_YEAR
    acc = np.zeros((n, n))
    for e in range(E):
        acc += w[e] * nd_shift(diff[e], (-my * t_yr[e] / ep.pix_arcsec, -mx * t_yr[e] / ep.pix_arcsec),
                               order=1, mode="constant", cval=0.0)
    filt = gaussian_filter(acc / w.sum(), W2_FWHM_ARCSEC / 2.3548 / ep.pix_arcsec)
    noise = 1.4826 * np.median(np.abs(filt - np.median(filt)))
    return (filt - np.median(filt)) / max(noise, 1e-12)


def search(ep: Epochs, pm_max: float = 3.0, pm_step: float = 0.1, pm_min: float = 0.0,
           t0_mjd: float = 57170.0):
    """Static-subtracted shift-and-stack over a grid of trial motions.

    Returns a DataFrame of trials with the best matched-filter S/N per trial motion and the
    peak's offset (arcsec, at t0) from the cutout centre, plus the S/N map of the best trial.
    """
    from scipy.ndimage import gaussian_filter, shift as nd_shift
    E, n, _ = ep.img.shape
    tmpl = np.median(ep.img, axis=0)
    diff = ep.img - tmpl
    w = 1.0 / np.maximum(ep.sig, 1e-9) ** 2
    t_yr = (ep.mjd - t0_mjd) / DAYS_PER_YEAR
    s_pix = W2_FWHM_ARCSEC / 2.3548 / ep.pix_arcsec
    grid = np.arange(-pm_max, pm_max + 1e-9, pm_step)
    rows = []
    best = (-np.inf, None, None)
    edge = int(np.ceil(pm_max * np.abs(t_yr).max() / ep.pix_arcsec)) + 2
    for mx in grid:
        for my in grid:
            if np.hypot(mx, my) < pm_min:
                continue
            acc = np.zeros((n, n))
            for e in range(E):
                # move epoch e back to t0: shift by -mu * t (east = +x, north = +y)
                acc += w[e] * nd_shift(diff[e], (-my * t_yr[e] / ep.pix_arcsec, -mx * t_yr[e] / ep.pix_arcsec),
                                       order=1, mode="constant", cval=0.0)
            stack = acc / w.sum()
            filt = gaussian_filter(stack, s_pix)
            # noise measured on the filtered stack itself (robust): resampled pixels are
            # correlated, so a formula from per-pixel noise would be wrong
            noise = 1.4826 * np.median(np.abs(filt - np.median(filt)))
            snr = (filt - np.median(filt)) / max(noise, 1e-12)
            inner = snr[edge:n - edge, edge:n - edge] if n - 2 * edge > 4 else snr
            k = np.unravel_index(np.argmax(inner), inner.shape)
            pk = float(inner[k])
            y, x = k[0] + (edge if inner is not snr else 0), k[1] + (edge if inner is not snr else 0)
            rows.append(dict(pmra=mx, pmdec=my, snr=pk,
                             dx_arcsec=(x - (n - 1) / 2) * ep.pix_arcsec, dy_arcsec=(y - (n - 1) / 2) * ep.pix_arcsec))
            if pk > best[0]:
                best = (pk, (mx, my), snr)
    return pd.DataFrame(rows), best
