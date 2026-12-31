"""Spectral types from binned SPHEREx spectra by template chi-square.

Templates: SPIFF hybrid grid M8-T9 (Gagne et al. 2026, Zenodo 19051216), F_lambda converted to F_nu, plus
M6 and M7 templates we build from bright known dwarfs with our own extraction (the SPIFF grid stops at M8).
Type numbers: M6 = 6, L0 = 10, T0 = 20.
"""
import re
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
DER, RAW = REPO / "data/derived/spherex", REPO / "data/raw/spherex"
BINS = pd.read_csv(RAW / "spiff/spherex_bins.csv").wavelength_center_um.values
USE = (BINS > 1.0)  # the published templates start at 1.007 um
FLOOR = 0.05  # model error as a fraction of the template: real spread between dwarfs of one type
N_DROP = 5


def type_name(x):
    x = round(x * 2) / 2
    c, v = ("M", x) if x < 10 else ("L", x - 10) if x < 20 else ("T", x - 20)
    return f"{c}{v:g}"


def bin_spectrum(t, max_lost=0.3):
    """Inverse-variance mean per SPHEREx channel, 4-sigma clipped; errors scaled up by the excess scatter."""
    t = t[t.flux_ujy.notna() & (t.psf_lost < max_lost) & (t.err_ujy < 3 * t.err_alone)].copy()
    t["b"] = np.abs(t.wave_um.values[:, None] - BINS).argmin(1)
    for _ in range(3):
        med = t.groupby("b").flux_ujy.transform("median")
        n = t.groupby("b").flux_ujy.transform("size")
        z = (t.flux_ujy - med) / np.hypot(t.err_ujy, 0.05 * med.abs())
        keep = (n < 3) | (z.abs() < 4)
        if keep.all():
            break
        t = t[keep]
    w = t.err_ujy ** -2
    g = pd.DataFrame({"b": t.b, "w": w, "fw": w * t.flux_ujy, "n": 1}).groupby("b").sum()
    f, e = np.full(len(BINS), np.nan), np.full(len(BINS), np.nan)
    f[g.index], e[g.index] = g.fw / g.w, g.w ** -0.5
    z = (t.flux_ujy - f[t.b]) / t.err_ujy
    scale = np.sqrt((z ** 2).sum() / max(len(t) - len(g), 1))
    return f, e * max(scale, 1), scale, len(t)


def load_templates(kind="field"):
    out = {}
    for p in sorted((RAW / "spiff/hybrid_csv").glob("*.csv")):
        name = p.name.replace("_spherex_standard.csv", "")
        m = re.fullmatch(r"([MLT])(\d)", name)
        if (kind == "field") != bool(m):
            continue
        d = pd.read_csv(p, skipinitialspace=True)
        d.columns = d.columns.str.strip()
        d = d.apply(pd.to_numeric, errors="coerce").dropna(subset=["WAVELENGTH_MICRONS", "FLUX_FLAMBDA"])
        fl = np.interp(BINS, d.WAVELENGTH_MICRONS, d.FLUX_FLAMBDA, left=np.nan)
        fnu = fl * BINS ** 2
        key = {"M": 0, "L": 10, "T": 20}[m[1]] + int(m[2]) if m else name
        out[key] = fnu / np.nanmedian(fnu[USE])
    return out


def chi2(f, e, tm, drop=N_DROP):
    ok = USE & np.isfinite(f) & np.isfinite(tm)
    f, e, tm = f[ok], e[ok], tm[ok]
    a = (f * tm / e ** 2).sum() / (tm ** 2 / e ** 2).sum()
    keep = np.ones(len(f), bool)
    for _ in range(6):
        s2 = e ** 2 + (FLOOR * a * tm) ** 2
        a = (f * tm / s2)[keep].sum() / (tm ** 2 / s2)[keep].sum()
        c = (f - a * tm) ** 2 / s2
        keep = np.ones(len(f), bool)
        keep[np.argsort(c)[len(c) - drop:]] = False
    # +ln|s2| would matter only if a changed a lot between templates; it does not
    return c[keep].sum(), a, keep.sum()


def grid(templates, step=0.5):
    k = sorted(templates)
    G = {}
    for x in np.arange(k[0], k[-1] + step / 2, step):
        lo, hi = max(q for q in k if q <= x), min(q for q in k if q >= x)
        w = 0 if hi == lo else (x - lo) / (hi - lo)
        G[x] = (1 - w) * templates[lo] + w * templates[hi]
    return G


def fit(f, e, G, corr=1.0):
    r = {x: chi2(f / corr, e / corr, tm) for x, tm in G.items()}
    x = np.array(list(r))
    c = np.array([v[0] for v in r.values()])
    n = r[x[c.argmin()]][2]
    red = c.min() / (n - 2)
    p = np.exp(-0.5 * (c - c.min()) / max(red, 1))
    p /= p.sum()
    mean = (p * x).sum()
    return dict(best=x[c.argmin()], mean=mean, sd=np.sqrt((p * (x - mean) ** 2).sum()), red_chi2=red, n_ch=n, scale=r[x[c.argmin()]][1])


def fit_own(f, e, Z, lo=0.80, hi=5.0, drop=N_DROP):
    """Fit our own templates (templates.npz). Model error = measured spread within a type, per channel."""
    ok = np.isfinite(f) & (BINS > lo) & (BINS < hi)
    ff, ee, sp = f[ok], e[ok], Z["spread"][ok]
    c, a = [], []
    for tm in Z["T"][:, ok]:
        s = (ff * tm / ee ** 2).sum() / (tm ** 2 / ee ** 2).sum()
        for _ in range(4):
            v = ee ** 2 + (sp * s * tm) ** 2
            q = (ff - s * tm) ** 2 / v
            k = q <= np.sort(q)[len(q) - drop - 1]
            s = (ff * tm / v)[k].sum() / (tm ** 2 / v)[k].sum()
        c.append(q[k].sum()), a.append(s)
    c, x = np.array(c), Z["grid"]
    red = c.min() / (k.sum() - 2)
    p = np.exp(-0.5 * (c - c.min()) / max(red, 1))
    p /= p.sum()
    m = (p * x).sum()
    return dict(best=x[c.argmin()], mean=m, sd=np.sqrt((p * (x - m) ** 2).sum()), red_chi2=red, n_ch=int(k.sum()),
                scale=a[c.argmin()], snr=np.nanmedian(ff / ee))
