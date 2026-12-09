"""Post-selection vetting chain for v4 survey leads (never feeds back into the cuts).

For each field given, takes the leads from out/<field>/vet_notes.csv and adds:
  novelty      published brown-dwarf lists (tools/novelty_check.py catalogues, cached)
  2MASS        nearest source within 9" (IRSA fp_psc, upload join), J-W2, bright neighbour
  Pan-STARRS   mean PSF/Kron i, z, y within 2" of the predicted PS1-epoch position (MAST)
  motion       does the 2MASS / Pan-STARRS position sit on the CatWISE motion track?
  Gaia DR4     from the field's crossmatch: parallax, motion agreement

verdict (one per lead):
  side-detection   a 2MASS source within 9" much brighter than the lead (J - W2 < 0.5)
  galaxy           Pan-STARRS i PSF - Kron > 0.05 mag, or SIMBAD lists a non-stellar object there
  strong candidate red (J-W2 >= 2; without 2MASS, i-z >= 1.4), point-like or no PS1, motion confirmed in
                   another survey, and Gaia DR4 parallax S/N >= 5 or Gaia motion agrees
  candidate        red, point-like or no PS1, motion confirmed in another survey
  red, unconfirmed red but motion not confirmed
  faint            no 2MASS or Pan-STARRS counterpart: cannot vet with these surveys
  not red          has photometry, colours not those of an L/T dwarf
Leads are not discoveries: every verdict here is a follow-up priority, not a classification.

Usage: python tools/vet_survey_leads.py s01 s02 ...   (BM_FIELDS=config/fields_survey.yaml)
Writes out/<field>/leads_vetted.csv; cached per field in data/raw/vetting/.
"""
import io
import json
import sys
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
sys.path.insert(0, "src")
sys.path.insert(0, "tools")
import numpy as np
import pandas as pd
import requests

import common as C
from novelty_check import CATALOGUES, load_catalogue

CATWISE_JYEAR = 2015.4
CACHE = Path("data/raw/vetting")


def novelty(leads):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    cl = SkyCoord(leads.ra_deg.to_numpy() * u.deg, leads.dec_deg.to_numpy() * u.deg)
    radius = np.minimum(3.0 + leads.pm_arcsec_yr.to_numpy() * 20.0, 30.0)
    kinds = [set() for _ in range(len(leads))]
    hits = [[] for _ in range(len(leads))]
    for cat, kind, desc in CATALOGUES:
        try:
            t = load_catalogue(cat)
        except Exception:
            continue
        if not len(t):
            continue
        ct = SkyCoord(t.ra_deg.to_numpy() * u.deg, t.dec_deg.to_numpy() * u.deg)
        i_l, _, sep, _ = ct.search_around_sky(cl, 30 * u.arcsec)
        for a, s in zip(i_l, sep.to(u.arcsec).value):
            if s <= radius[a]:
                kinds[a].add(kind)
                hits[a].append(f"{cat} {s:.1f}\"")
    return (["known" if "known" in k else "listed candidate" if k else "apparently new" for k in kinds],
            ["; ".join(sorted(set(h))) for h in hits])


def tmass(leads, cache):
    f = cache / "tmass.parquet"
    if f.exists():
        return pd.read_parquet(f)
    import pyvo
    from astropy.table import Table
    up = Table({"lid": np.arange(len(leads)), "ra": leads.ra_deg.to_numpy(), "dec": leads.dec_deg.to_numpy()})
    q = ("SELECT u.lid, f.ra, f.dec, f.j_m, f.h_m, f.k_m, f.ph_qual, f.jdate FROM fp_psc f, TAP_UPLOAD.t u "
         "WHERE CONTAINS(POINT('ICRS', f.ra, f.dec), CIRCLE('ICRS', u.ra, u.dec, 0.0025)) = 1")
    svc = pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP")
    for k in range(4):
        try:
            t = svc.run_sync(q, uploads={"t": up}).to_table().to_pandas()
            break
        except Exception:
            time.sleep(10 * (k + 1))
    else:
        raise RuntimeError("2MASS upload query failed")
    t.to_parquet(f)
    (cache / "tmass.query.txt").write_text(f"{time.strftime('%Y-%m-%dT%H:%M:%S')}\n{q}\n")
    return t


def ps1(ra, dec, cache, key):
    f = cache / f"ps1_{key}.csv"
    if f.exists():
        try:
            return pd.read_csv(f)
        except pd.errors.EmptyDataError:
            return pd.DataFrame()
    if dec < -30.5:
        pd.DataFrame().to_csv(f, index=False)
        return pd.DataFrame()
    url = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv"
    cols = "raMean,decMean,epochMean,nDetections,iMeanPSFMag,iMeanKronMag,zMeanPSFMag,yMeanPSFMag"
    for k in range(4):
        try:
            r = requests.get(url, params={"ra": ra, "dec": dec, "radius": 6 / 3600, "columns": f"[{cols}]",
                                          "nDetections.gte": 2}, timeout=60)
            r.raise_for_status()
            d = pd.read_csv(io.StringIO(r.text)) if r.text.strip() else pd.DataFrame()
            d.to_csv(f, index=False)
            return d
        except Exception:
            time.sleep(5 * (k + 1))
    return pd.DataFrame()


def offset_ok(ra0, dec0, pmra, pmdec, ra1, dec1, dt, tol=1.2):
    """Does a position dt years from CatWISE agree with the CatWISE track? (arcsec)"""
    dx = (ra1 - ra0) * np.cos(np.radians(dec0)) * 3600
    dy = (dec1 - dec0) * 3600
    px, py = pmra * dt, pmdec * dt
    return float(np.hypot(dx - px, dy - py)), float(np.hypot(px, py)), float(np.hypot(dx, dy))


def vet_field(field):
    v = pd.read_csv(f"out/{field}/vet_notes.csv")
    leads = v[v.auto_label == "lead"].copy().reset_index(drop=True)
    out_f = Path(f"out/{field}/leads_vetted.csv")
    if not len(leads):
        leads.to_csv(out_f, index=False)
        return leads
    cache = CACHE / field
    cache.mkdir(parents=True, exist_ok=True)
    cw = pd.read_parquet(f"data/derived/{field}/catwise.parquet").drop_duplicates("source_id").set_index("source_id")
    xm = pd.read_parquet(f"data/derived/{field}/xmatch.parquet").drop_duplicates("source_id").set_index("source_id")
    # vet_notes.csv rounds positions to 0.001 deg; take full-precision CatWISE positions (MJD 57170)
    leads["ra_deg"] = cw.reindex(leads.source_id)["ra_deg"].to_numpy()
    leads["dec_deg"] = cw.reindex(leads.source_id)["dec_deg"].to_numpy()
    leads["pmra_arcsec_yr"] = cw.reindex(leads.source_id)["pmra_arcsec_yr"].to_numpy()
    leads["pmdec_arcsec_yr"] = cw.reindex(leads.source_id)["pmdec_arcsec_yr"].to_numpy()
    leads["novelty"], leads["novelty_matches"] = novelty(leads)
    g = xm.reindex(leads.source_id)
    for c in ["gaia_source_id", "gaia_g", "gaia_plx_mas", "gaia_plx_err_mas", "gaia_pmra_mas_yr", "gaia_pmdec_mas_yr",
              "gaia_sep_arcsec", "gaia_ruwe"]:
        leads[c] = g[c].to_numpy()

    tm = tmass(leads, cache)
    rows = []
    for i, L in leads.iterrows():
        r = {}
        t = tm[tm.lid == i]
        if len(t):
            dd = np.hypot((t.ra - L.ra_deg) * np.cos(np.radians(L.dec_deg)), t.dec - L.dec_deg) * 3600
            t = t.assign(sep=dd.to_numpy())
            r["bright_2mass_neighbour"] = bool(((t.j_m - L.w2mpro) < 0.5).any())
            n = t.sort_values("sep").iloc[0]
            r.update(tmass_j=n.j_m, tmass_k=n.k_m, tmass_qual=n.ph_qual, tmass_sep_arcsec=n.sep,
                     j_minus_w2=n.j_m - L.w2mpro, j_minus_k=n.j_m - n.k_m)
            jy = 2000.0 + (float(n.jdate) - 2451544.5) / 365.25
            res, pred, obs = offset_ok(L.ra_deg, L.dec_deg, L.pmra_arcsec_yr, L.pmdec_arcsec_yr, n.ra, n.dec,
                                       jy - CATWISE_JYEAR)
            r.update(tmass_track_resid_arcsec=res, tmass_pred_shift_arcsec=pred)
        else:
            r["bright_2mass_neighbour"] = False
        dt_ps = 2012.0 - CATWISE_JYEAR
        pra = L.ra_deg + L.pmra_arcsec_yr * dt_ps / 3600 / np.cos(np.radians(L.dec_deg))
        pde = L.dec_deg + L.pmdec_arcsec_yr * dt_ps / 3600
        p = ps1(pra, pde, cache, L.source_id)
        if len(p):
            p = p[(p.iMeanPSFMag > 0) | (p.zMeanPSFMag > 0) | (p.yMeanPSFMag > 0)]
        if len(p):
            dd = np.hypot((p.raMean - pra) * np.cos(np.radians(pde)), p.decMean - pde) * 3600
            p = p.assign(sep=dd.to_numpy()).sort_values("sep")
            n = p.iloc[0]
            near = p[p.sep <= 4.0]
            r["ps_extended_within_4"] = bool(((near.iMeanPSFMag - near.iMeanKronMag) > 0.3).any())
            if n.sep <= 2.0:
                ps_jy = 2000.0 + (float(n.epochMean) - 51544.5) / 365.25 if n.epochMean > 0 else 2012.0
                res, pred, _ = offset_ok(L.ra_deg, L.dec_deg, L.pmra_arcsec_yr, L.pmdec_arcsec_yr, n.raMean,
                                         n.decMean, ps_jy - CATWISE_JYEAR)
                ok = lambda x: x if x > 0 else np.nan
                r.update(ps_i=ok(n.iMeanPSFMag), ps_z=ok(n.zMeanPSFMag), ps_y=ok(n.yMeanPSFMag),
                         ps_i_psf_minus_kron=ok(n.iMeanPSFMag) - ok(n.iMeanKronMag) if n.iMeanKronMag > 0 else np.nan,
                         ps_track_resid_arcsec=res, ps_pred_shift_arcsec=pred)
        rows.append(r)
    leads = pd.concat([leads, pd.DataFrame(rows)], axis=1)
    for c in ["ps_extended_within_4", "ps_i", "ps_z", "ps_y", "ps_i_psf_minus_kron", "j_minus_w2", "j_minus_k", "tmass_track_resid_arcsec",
              "tmass_pred_shift_arcsec", "ps_track_resid_arcsec", "ps_pred_shift_arcsec"]:
        if c not in leads:
            leads[c] = np.nan
    leads["ps_i_minus_z"] = leads.ps_i - leads.ps_z
    leads["verdict"] = leads.apply(verdict, axis=1)
    leads.to_csv(out_f, index=False)
    return leads


def moved(resid, pred):
    """Position on the CatWISE track, and the track long enough to tell (>= 1.5")."""
    return pd.notna(resid) and resid <= 1.2 and pred >= 1.5


def verdict(L):
    if L.bright_2mass_neighbour:
        return "side-detection"
    if "non-stellar type" in str(L.note):  # vet.py: SIMBAD object in the cone is a galaxy, QSO, ...
        return "galaxy"
    if pd.notna(L.ps_i_psf_minus_kron) and L.ps_i_psf_minus_kron > 0.05:
        return "galaxy"
    if L.get("ps_extended_within_4") == True and pd.isna(L.ps_i):  # only an extended PS1 source nearby
        return "galaxy"
    has_phot = pd.notna(L.j_minus_w2) or pd.notna(L.ps_i_minus_z) or pd.notna(L.ps_z)
    if not has_phot:
        return "faint"
    # late-M/L colours: J-W2 >= 2 where 2MASS sees it; otherwise PS1 i-z >= 1.4 (about M8 and later)
    red = (L.j_minus_w2 >= 2.0) if pd.notna(L.j_minus_w2) else (pd.notna(L.ps_i_minus_z) and L.ps_i_minus_z >= 1.4)
    if not red:
        return "not red"
    conf = moved(L.tmass_track_resid_arcsec, L.tmass_pred_shift_arcsec) or moved(L.ps_track_resid_arcsec,
                                                                                    L.ps_pred_shift_arcsec)
    if not conf:
        return "red, unconfirmed"
    plx_snr = L.gaia_plx_mas / L.gaia_plx_err_mas if pd.notna(L.gaia_plx_err_mas) and L.gaia_plx_err_mas > 0 else 0
    gpm_ok = (pd.notna(L.gaia_pmra_mas_yr) and np.hypot(L.gaia_pmra_mas_yr / 1000 - L.pmra_arcsec_yr,
                                                         L.gaia_pmdec_mas_yr / 1000 - L.pmdec_arcsec_yr) < 0.03)
    return "strong candidate" if (plx_snr >= 5 or gpm_ok) else "candidate"


if __name__ == "__main__":
    for f in sys.argv[1:]:
        d = vet_field(f)
        print(f, len(d), d.verdict.value_counts().to_dict() if len(d) else {})
