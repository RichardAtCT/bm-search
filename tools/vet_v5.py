"""Version 5 post-selection vetting (replaces tools/vet_survey_leads.py rules; never feeds the cuts).

Fixes from the audit (finding 2):
  * 2MASS is matched at the position the CatWISE motion predicts for that 2MASS source's own
    epoch (search radius 9" + |pm| x 17 yr, then nearest to the prediction within 2"), so fast
    movers find themselves, not a background star.
  * Pan-STARRS likewise at its own mean epoch; the galaxy rule (i PSF - Kron) only applies
    where i is bright enough for the difference to mean something.
  * colour is judged with W1-W2 and J-W2 together (rules in classify(), set on training data:
    known dwarfs recovered in the 90 spent fields vs the v4 "not red" leads), and T-like
    sources (W1-W2 >= 0.8) are kept even with no optical/near-IR counterpart.
  * the bright-neighbour (side-detection) test uses 2MASS sources that are NOT the lead itself.

Input: a DataFrame with source_id, ra_deg, dec_deg (CatWISE, MJD 57170), pmra_arcsec_yr,
pmdec_arcsec_yr, w1mpro, w2mpro, w1w2 and optionally gaia_* columns and a vet.py note.
Cache: data/raw/vetting_v5/ (2MASS per batch key, Pan-STARRS per source).

verdict values:
  side-detection     a 2MASS star brighter than the lead (J < W2 + 0.5) within 9", not the lead
  galaxy             extended in Pan-STARRS (bright enough to tell) or SIMBAD non-stellar
  M dwarf colours    counterpart found, colours of an M dwarf
  T-like, no counterpart    W1-W2 >= 0.8 with no 2MASS/PS1 detection: cold candidate, needs deep data
  L-like, no counterpart    0.4 <= W1-W2 < 0.8, no 2MASS/PS1 detection (typical of faint late L)
  faint, no counterpart     W1-W2 < 0.4 and no 2MASS/PS1 detection
  L/T candidate      ultracool colours, and the motion is confirmed (2MASS/PS1 on the track, or
                     Gaia/unTimely agrees)
  L/T, motion unconfirmed   ultracool colours, motion not independently confirmed
strong = L/T candidate with a Gaia parallax S/N >= 5 putting it at M_G >= 16.9 (L0 or later).
"""
import hashlib
import io
import sys
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
sys.path.insert(0, "src")
import numpy as np
import pandas as pd
import requests

CATWISE_JYEAR = 2015.4
CACHE = Path("data/raw/vetting_v5")


def tmass(df, tag):
    """All 2MASS PSC sources within 9" + |pm| x 17 yr (cap 60") of each row (cached by tag)."""
    CACHE.mkdir(parents=True, exist_ok=True)
    key = hashlib.sha256(("|".join(df.source_id.astype(str))).encode()).hexdigest()[:12]
    f = CACHE / f"tmass_{tag}_{key}.parquet"
    if f.exists():
        return pd.read_parquet(f)
    import pyvo
    from astropy.table import Table
    pm = np.hypot(df.pmra_arcsec_yr.fillna(0), df.pmdec_arcsec_yr.fillna(0)).to_numpy()
    rad = np.minimum(9.0 + pm * 17.0, 60.0) / 3600
    parts = []
    svc = pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP")
    q = ("SELECT u.lid, f.ra, f.dec, f.j_m, f.h_m, f.k_m, f.ph_qual, f.jdate FROM fp_psc f, TAP_UPLOAD.t u "
         "WHERE CONTAINS(POINT('ICRS', f.ra, f.dec), CIRCLE('ICRS', u.ra, u.dec, u.rad)) = 1")
    for s in range(0, len(df), 2000):
        up = Table({"lid": np.arange(s, min(s + 2000, len(df))), "ra": df.ra_deg.to_numpy()[s:s + 2000],
                    "dec": df.dec_deg.to_numpy()[s:s + 2000], "rad": rad[s:s + 2000]})
        for k in range(5):
            try:
                parts.append(svc.run_sync(q, uploads={"t": up}).to_table().to_pandas())
                break
            except Exception:
                time.sleep(15 * (k + 1))
        else:
            raise RuntimeError("2MASS upload query failed")
    t = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=["lid", "ra", "dec", "j_m", "h_m", "k_m", "ph_qual", "jdate"])
    t.to_parquet(f)
    (CACHE / f"tmass_{tag}_{key}.query.txt").write_text(f"{time.strftime('%Y-%m-%dT%H:%M:%S')}\n{q}\n")
    return t


def ps1(ra, dec, sid):
    f = CACHE / "ps1" / f"{sid}.csv"
    f.parent.mkdir(parents=True, exist_ok=True)
    if f.exists():
        try:
            return pd.read_csv(f)
        except pd.errors.EmptyDataError:
            return pd.DataFrame()
    if dec < -30.5:
        f.write_text("")
        return pd.DataFrame()
    url = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv"
    cols = "raMean,decMean,epochMean,nDetections,iMeanPSFMag,iMeanKronMag,zMeanPSFMag,yMeanPSFMag"
    for k in range(4):
        try:
            r = requests.get(url, params={"ra": ra, "dec": dec, "radius": 8 / 3600, "columns": f"[{cols}]",
                                          "nDetections.gte": 2}, timeout=60)
            r.raise_for_status()
            d = pd.read_csv(io.StringIO(r.text)) if r.text.strip() else pd.DataFrame()
            d.to_csv(f, index=False)
            return d
        except Exception:
            time.sleep(5 * (k + 1))
    return pd.DataFrame()


def predicted(L, jy):
    dt = jy - CATWISE_JYEAR
    ra = L.ra_deg + L.pmra_arcsec_yr * dt / 3600 / np.cos(np.radians(L.dec_deg))
    dec = L.dec_deg + L.pmdec_arcsec_yr * dt / 3600
    return ra, dec, float(np.hypot(L.pmra_arcsec_yr, L.pmdec_arcsec_yr) * abs(dt))


def sep_arcsec(ra1, dec1, ra2, dec2):
    return np.hypot((np.asarray(ra1) - ra2) * np.cos(np.radians(dec2)), np.asarray(dec1) - dec2) * 3600


def galaxy_threshold(i_mag):
    """i PSF - Kron above which a source counts as extended (noise grows past i ~ 20)."""
    if not np.isfinite(i_mag) or i_mag > 21.0:
        return np.inf
    return 0.05 if i_mag <= 19.5 else 0.05 + 0.3 * (i_mag - 19.5) / 1.5


def measure(df, tag, ps1_workers=8):
    df = df.reset_index(drop=True).copy()
    tm = tmass(df, tag)
    jy_2m = 2000.0 + (tm.jdate.astype(float) - 2451544.5) / 365.25 if len(tm) else pd.Series(dtype=float)
    tm = tm.assign(jy=jy_2m)
    from concurrent.futures import ThreadPoolExecutor
    pra = df.ra_deg + df.pmra_arcsec_yr.fillna(0) * (2012.0 - CATWISE_JYEAR) / 3600 / np.cos(np.radians(df.dec_deg))
    pde = df.dec_deg + df.pmdec_arcsec_yr.fillna(0) * (2012.0 - CATWISE_JYEAR) / 3600
    with ThreadPoolExecutor(ps1_workers) as ex:
        psl = list(ex.map(lambda a: ps1(*a), zip(pra, pde, df.source_id.astype(str))))
    rows = []
    for i, L in df.iterrows():
        r = {}
        t = tm[tm.lid == i]
        own = None
        if len(t):
            pr = [predicted(L, jy) for jy in t.jy]
            d_pred = np.array([sep_arcsec(a.ra, a.dec, p[0], p[1]) for (_, a), p in zip(t.iterrows(), pr)])
            t = t.assign(d_pred=d_pred, d_now=sep_arcsec(t.ra, t.dec, L.ra_deg, L.dec_deg))
            k = int(np.argmin(d_pred))
            if d_pred[k] <= 2.0:
                own = t.iloc[k]
                r.update(tmass_j=own.j_m, tmass_h=own.h_m, tmass_k=own.k_m, tmass_qual=own.ph_qual,
                         tmass_resid_arcsec=own.d_pred, tmass_shift_arcsec=pr[k][2])
            others = t if own is None else t.drop(t.index[k])
            others = others[others.d_now <= 9.0]
            r["bright_2mass_neighbour"] = bool(((others.j_m - L.w2mpro) < 0.5).any())
        else:
            r["bright_2mass_neighbour"] = False
        p = psl[i]
        if len(p):
            p = p[(p.iMeanPSFMag > 0) | (p.zMeanPSFMag > 0) | (p.yMeanPSFMag > 0)].copy()
        if len(p):
            jy = np.where(p.epochMean > 0, 2000.0 + (p.epochMean - 51544.5) / 365.25, 2012.0)
            pr = [predicted(L, j) for j in jy]
            p["d_pred"] = [sep_arcsec(a.raMean, a.decMean, q[0], q[1]) for (_, a), q in zip(p.iterrows(), pr)]
            k = int(np.argmin(p.d_pred.to_numpy()))
            n = p.iloc[k]
            ok = lambda x: x if x > 0 else np.nan
            if n.d_pred <= 2.0:
                r.update(ps_i=ok(n.iMeanPSFMag), ps_z=ok(n.zMeanPSFMag), ps_y=ok(n.yMeanPSFMag),
                         ps_i_psf_minus_kron=(ok(n.iMeanPSFMag) - ok(n.iMeanKronMag)) if n.iMeanKronMag > 0 else np.nan,
                         ps_resid_arcsec=n.d_pred, ps_shift_arcsec=pr[k][2])
            near = p[p.d_pred <= 4.0]
            ext = [(a.iMeanPSFMag - a.iMeanKronMag) > max(0.3, galaxy_threshold(a.iMeanPSFMag))
                   for _, a in near.iterrows() if a.iMeanPSFMag > 0 and a.iMeanKronMag > 0]
            r["ps_extended_near"] = bool(any(ext))
        rows.append(r)
    m = pd.DataFrame(rows)
    for c in ["tmass_j", "tmass_h", "tmass_k", "tmass_resid_arcsec", "tmass_shift_arcsec", "ps_i", "ps_z", "ps_y",
              "ps_i_psf_minus_kron", "ps_resid_arcsec", "ps_shift_arcsec", "ps_extended_near"]:
        if c not in m:
            m[c] = np.nan
    out = pd.concat([df, m], axis=1)
    out["j_minus_w2"] = out.tmass_j - out.w2mpro
    out["j_minus_k"] = out.tmass_j - out.tmass_k
    out["ps_i_minus_z"] = out.ps_i - out.ps_z
    out["ps_z_minus_y"] = out.ps_z - out.ps_y
    return out


# colour rules (set on training data, see tools/calibrate_vet_v5.py)
RULES = {"t_w1w2": 0.8, "l_nocp_w1w2": 0.4, "l_w1w2_min": 0.2, "l_jw2_min": 1.6, "l_iz_min": 1.3, "l_zy_min": 0.75}


def ultracool_colours(L, rules=RULES):
    if np.isfinite(L.w1w2) and L.w1w2 >= rules["t_w1w2"]:
        return True
    if not (np.isfinite(L.w1w2) and L.w1w2 >= rules["l_w1w2_min"]):
        return False
    if pd.notna(L.j_minus_w2):
        return L.j_minus_w2 >= rules["l_jw2_min"]
    if pd.notna(L.ps_i_minus_z):
        return L.ps_i_minus_z >= rules["l_iz_min"]
    if pd.notna(L.ps_z_minus_y):
        return L.ps_z_minus_y >= rules["l_zy_min"]
    return False


def motion_confirmed(L):
    for res, shift in [(L.tmass_resid_arcsec, L.tmass_shift_arcsec), (L.ps_resid_arcsec, L.ps_shift_arcsec)]:
        if pd.notna(res) and res <= 1.2 and shift >= 1.5:
            return True
    g = L.get("gaia_pmra_mas_yr")
    if pd.notna(g) and np.hypot(g / 1000 - L.pmra_arcsec_yr, L.gaia_pmdec_mas_yr / 1000 - L.pmdec_arcsec_yr) < 0.04:
        return True
    ut = L.get("ut_pm_snr")
    if pd.notna(ut) and ut >= 5 and pd.notna(L.get("ut_pm_arcsec_yr")) and L.ut_pm_arcsec_yr >= 0.1:
        return True
    return False


def classify(L, rules=RULES):
    if L.bright_2mass_neighbour:
        return "side-detection"
    if "non-stellar type" in str(L.get("note", "")):
        return "galaxy"
    if pd.notna(L.ps_i_psf_minus_kron) and L.ps_i_psf_minus_kron > galaxy_threshold(L.ps_i):
        return "galaxy"
    has = pd.notna(L.tmass_j) or pd.notna(L.ps_z) or pd.notna(L.ps_y) or pd.notna(L.ps_i)
    if not has:
        if L.ps_extended_near == True:  # noqa: E712
            return "galaxy"
        if np.isfinite(L.w1w2) and L.w1w2 >= rules["t_w1w2"]:
            return "T-like, no counterpart"
        if np.isfinite(L.w1w2) and L.w1w2 >= rules["l_nocp_w1w2"]:
            return "L-like, no counterpart"
        return "faint, no counterpart"
    if not ultracool_colours(L, rules):
        return "M dwarf colours"
    return "L/T candidate" if motion_confirmed(L) else "L/T, motion unconfirmed"


KEPT = ["L/T candidate", "L/T, motion unconfirmed", "T-like, no counterpart", "L-like, no counterpart"]


def verdicts(m, rules=RULES):
    m = m.copy()
    m["verdict"] = m.apply(lambda L: classify(L, rules), axis=1)
    plx = m.get("gaia_plx_mas", pd.Series(np.nan, index=m.index))
    plxe = m.get("gaia_plx_err_mas", pd.Series(np.nan, index=m.index))
    g = m.get("gaia_g", pd.Series(np.nan, index=m.index))
    good_plx = (plx / plxe) >= 5
    m["abs_g"] = np.where(good_plx, g + 5 * np.log10(plx / 100), np.nan)
    # M_G of field dwarfs: ~15.5 at M7, ~16.9 at L0, ~18+ at L3 (Gaia ultracool samples)
    m["abs_g_class"] = np.select([~good_plx, m.abs_g >= 16.9, m.abs_g >= 15.5], ["", "L or later", "late M"], "M")
    m["strong"] = (m.verdict == "L/T candidate") & good_plx & (m.abs_g >= 16.9)
    return m
