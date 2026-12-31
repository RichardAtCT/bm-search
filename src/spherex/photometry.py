"""Forced PSF photometry on the SPHEREx cutouts, fitting the target and its catalogued neighbours together.

Positions are fixed (Gaia DR3 / CatWISE2020, moved to each image's date), so every flux is a linear
least-squares amplitude and negative fluxes are kept: faint channels are not biased high.
Output: data/derived/spherex/spectra/<key>.csv, one row per image.
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy.interpolate import RectBivariateSpline

REPO = Path(__file__).resolve().parents[2]
RAW, DER = REPO / "data/raw/spherex", REPO / "data/derived/spherex"
UJY_PER_MJYSR_ARCSEC2 = 23.504431  # 1 MJy/sr over 1 arcsec^2, in microJy
BAD_BITS = (0, 1, 2, 4, 6, 7, 9, 10, 11, 14, 15, 17, 19)  # all but FULLSAMPLE (12) and SOURCE (21)
BADMASK = sum(1 << b for b in BAD_BITS)
FIT_RADIUS_PX, NB_RADIUS_PX = 4.5, 7.5
_EP = {}


def epsf(coll, det, x, y):
    """Interpolator for the ePSF of the nearest detector zone (sums to ~1 on native pixels)."""
    if not _EP:
        z = np.load(RAW / "epsf.npz")
        _EP.update({k: z[k] for k in z.files}, cache={})
    k = f"{coll}_{int(det)}"
    i = int(np.argmin((_EP[k + "_x"] - x) ** 2 + (_EP[k + "_y"] - y) ** 2))
    if (k, i) not in _EP["cache"]:
        a = np.arange(33.0)
        _EP["cache"][k, i] = RectBivariateSpline(a, a, _EP[k][i] * 25.0, kx=3, ky=3, s=0)
    return _EP["cache"][k, i]


def render(sp, xx, yy, xc, yc):
    u, v = (xx - xc) * 5 + 16, (yy - yc) * 5 + 16
    ok = (u >= 0) & (u <= 32) & (v >= 0) & (v <= 32)
    return np.where(ok, sp.ev(np.clip(v, 0, 32), np.clip(u, 0, 32)), 0.0)


def neighbour_list(s, nb, mjd_ref=61000.0, keep_close=False):
    """Neighbour offsets (arcsec E, N from target at ref date) and motions relative to the target."""
    ep = 2000 + (mjd_ref - 51544.5) / 365.25
    cosd = np.cos(np.radians(s.dec_deg))
    out = []
    for cat, e0, sc in (("gaia", 2016.0, 1.0), ("catwise", 2015.4, 1000.0)):
        q = nb[nb["cat"] == cat]
        pr, pd_ = (q.pmra.fillna(0) * sc, q.pmdec.fillna(0) * sc) if cat == "gaia" else (0 * q.ra, 0 * q.ra)
        dt_n, dt_t = ep - e0, ep - s.ref_epoch_jyear
        dx = (q.ra - s.ra_deg) * cosd * 3600 + pr * dt_n / 1000 - s.pmra_mas_yr * dt_t / 1000
        dy = (q.dec - s.dec_deg) * 3600 + pd_ * dt_n / 1000 - s.pmdec_mas_yr * dt_t / 1000
        # the target's own catalogue row: where the target was at that catalogue's epoch
        ox = (q.ra - s.ra_deg) * cosd * 3600 - s.pmra_mas_yr * (e0 - s.ref_epoch_jyear) / 1000
        oy = (q.dec - s.dec_deg) * 3600 - s.pmdec_mas_yr * (e0 - s.ref_epoch_jyear) / 1000
        own = np.hypot(ox, oy) < 1.8
        w1t = q.w1mpro[own].min() if cat == "catwise" and own.any() else 15.5
        for i in np.where(~own)[0]:
            r = q.iloc[i]
            d = np.hypot(dx.iloc[i], dy.iloc[i])
            if cat == "gaia":
                if r.g > 20.7 or (d < 2.5 and not keep_close):
                    continue
            else:
                if r.w1mpro > w1t + 2.0 or d < 5.0:
                    continue
                if any(np.hypot(dx.iloc[i] - o[0], dy.iloc[i] - o[1]) < 3.0 for o in out):
                    continue
            out.append((dx.iloc[i], dy.iloc[i], (pr.iloc[i] - s.pmra_mas_yr) / 1000, (pd_.iloc[i] - s.pmdec_mas_yr) / 1000,
                        cat, r.g if cat == "gaia" else r.w1mpro))
    return out


def extract(s, nb, inject=None, shift=(0.0, 0.0)):
    """inject = function(wave_um) -> microJy: adds a fake source at `shift` arcsec (E, N) and measures there."""
    d = np.load(RAW / f"cutouts/{s.key}.npz")
    nbs = neighbour_list(s, nb, keep_close=s.role.startswith("companion"))
    yy, xx = np.mgrid[0:21, 0:21].astype(float)
    rows = []
    D = {k: d[k] for k in d.files}
    for i in range(len(D["mjd"])):
        J = D["jac"][i]
        x0, y0 = D["x0"][i], D["y0"][i]
        xc, yc = np.array([D["xc"][i] - x0, D["yc"][i] - y0]) + J @ np.asarray(shift)
        sp = epsf(D["coll"][i], D["det"][i], D["xc"][i], D["yc"][i])
        img, var, flg = D["img"][i].astype(float), D["var"][i].astype(float), D["flg"][i]
        good = np.isfinite(img) & np.isfinite(var) & (var > 0) & ((flg & BADMASK) == 0)
        pt = render(sp, xx, yy, xc, yc)
        conv = UJY_PER_MJYSR_ARCSEC2 * D["omega"][i]
        if inject is not None:
            f = inject(D["wave"][i]) / conv
            img = img + f * pt  # noise change from the fake's own photons ignored: background-limited
        win = np.hypot(xx - xc, yy - yc) <= FIT_RADIUS_PX
        lost = pt[win & ~good].clip(0).sum() / pt[win].sum()
        m = win & good
        comps = [pt]
        if shift != (0.0, 0.0):
            comps.append(render(sp, xx, yy, D["xc"][i] - x0, D["yc"][i] - y0))
        dtn = (D["mjd"][i] - 61000.0) / 365.25
        for nx, ny, vx, vy, *_ in nbs:
            px, py = np.array([D["xc"][i] - x0, D["yc"][i] - y0]) + J @ np.array([nx + vx * dtn, ny + vy * dtn])
            if np.hypot(px - xc, py - yc) < NB_RADIUS_PX:
                p = render(sp, xx, yy, px, py)
                if p[m].sum() > 0.02:
                    comps.append(p)
        A = np.array([c[m] for c in comps] + [np.ones(m.sum()), xx[m] - xc, yy[m] - yc]).T
        rec = dict(mjd=D["mjd"][i], wave_um=D["wave"][i], band_um=D["band"][i], det=D["det"][i], coll=D["coll"][i],
                   n_pix=int(m.sum()), n_comp=len(comps), psf_lost=lost)
        if m.sum() > A.shape[1] + 8 and D["finast"][i] == 0:
            w = 1 / np.sqrt(var[m])
            try:
                C = np.linalg.inv((A * w[:, None]).T @ (A * w[:, None]))
            except np.linalg.LinAlgError:
                continue
            p = C @ ((A * w[:, None]).T @ (img[m] * w))
            chi2 = (((img[m] - A @ p) * w) ** 2).sum() / (m.sum() - A.shape[1])
            rec.update(flux_ujy=p[0] * conv, err_ujy=np.sqrt(C[0, 0] * max(chi2, 1)) * conv, chi2r=chi2,
                       err_alone=1 / np.sqrt((pt[m] ** 2 / var[m]).sum()) * conv, bg=p[len(comps)])
        rows.append(rec)
    return pd.DataFrame(rows), nbs


def job(rec):
    s = SimpleNamespace(**rec)
    nb = NB[NB.key == s.key]
    t, nbs = extract(s, nb)
    t.to_csv(DER / f"spectra/{s.key}.csv", index=False, float_format="%.6g")
    close = min((np.hypot(o[0], o[1]) for o in nbs), default=np.nan)
    return f"{s.key} {s.role} n={len(t)} fitted={t.flux_ujy.notna().sum()} neighbours={len(nbs)} closest={close:.1f}\" chi2r={t.chi2r.median():.2f} S/N per image={np.nanmedian(t.flux_ujy / t.err_ujy):.1f}"


NB = pd.read_csv(DER / "neighbours.csv", low_memory=False)
if __name__ == "__main__":
    (DER / "spectra").mkdir(exist_ok=True)
    S = pd.read_csv(DER / "sample_astrom.csv")
    S = S[[(RAW / f"cutouts/{k}.npz").exists() for k in S.key]]
    S = S[S.key.isin(sys.argv[1:])] if len(sys.argv) > 1 else S[[not (DER / f"spectra/{k}.csv").exists() for k in S.key]]
    with ProcessPoolExecutor(3) as ex:
        for m in ex.map(job, S.to_dict("records")):
            print(m, flush=True)
