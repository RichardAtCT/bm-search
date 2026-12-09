"""Vetting helper (labels only, never a cut): extra checks on unlisted survivors.

For every `lead` / `check` survivor in <out>/<field>/vet_notes.csv this adds:
  * Gaia DR4 counterpart (released 2 Dec 2026): position propagated from J2017.5 to the
    CatWISE epoch, parallax, absolute G, motion agreement with CatWISE;
  * near-infrared J from UKIDSS LAS DR11+, VHS DR5 (NOIRLab Data Lab) or 2MASS PSC (IRSA),
    with the UKIDSS/VHS morphology class (-1 star, +1 galaxy);
  * J-W2 compared with the locus of known L/T dwarfs (UltracoolSheet) at the same W1-W2;
  * whether the object is already in Karpov+2025 (unTimely movers, A&A 695, A195) or the
    SPHEREx SPIFF library (Gagne+2026, arXiv:2604.22012), with that list's spectral type.

It does not touch the recovery numbers: known objects and cuts are not involved.
Run: .venv/bin/python tools/clean_leads.py --fields dev test test2 test3 --notes-root DIR --out FILE
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import io
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
DL_TAP = "https://datalab.noirlab.edu/tap/sync"
CATWISE_JYEAR = 2015.4  # MJD 57170
GAIA_DR4_JYEAR = 2017.5  # ref_epoch checked in gaiadr4.gaia_source


def tap(url: str, q: str, tries: int = 4) -> pd.DataFrame:
    """Sync ADQL; accepts CSV or VOTable replies (Data Lab always answers in VOTable).
    A reply with QUERY_STATUS=ERROR is not retried and raises, so a bad query cannot pass silently."""
    from astropy.io.votable import parse_single_table
    for i in range(tries):
        try:
            r = requests.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                         "RESPONSEFORMAT": "csv", "QUERY": q}, timeout=90)
        except requests.RequestException:
            time.sleep(2 * (i + 1))
            continue
        if r.ok and not r.text.lstrip().startswith("<"):
            return pd.read_csv(io.StringIO(r.text))
        if r.ok:
            if 'value="ERROR"' in r.text:
                raise RuntimeError(f"TAP error from {url}: {r.text[:300]}")
            return parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()
        time.sleep(2 * (i + 1))
    return pd.DataFrame()


def sep_arcsec(ra1, de1, ra2, de2):
    ra1, de1, ra2, de2 = map(np.radians, (ra1, de1, ra2, de2))
    s = np.sin((de2 - de1) / 2) ** 2 + np.cos(de1) * np.cos(de2) * np.sin((ra2 - ra1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(s))) * 3600


def gaia_dr4(ra, dec, pm_arcsec_yr):
    r = (3 + abs(pm_arcsec_yr) * 3) / 3600
    g = tap(GAIA_TAP, f"""SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, pm,
        phot_g_mean_mag, phot_rp_mean_mag, ruwe FROM gaiadr4.gaia_source
        WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({ra},{dec},{r}))""")
    if g.empty:
        return {"dr4_match": False}
    dt = CATWISE_JYEAR - GAIA_DR4_JYEAR
    pmra = g["pmra"].fillna(0) / 3.6e6  # mas/yr -> deg/yr
    pmde = g["pmdec"].fillna(0) / 3.6e6
    ra_c = g["ra"] + pmra * dt / np.cos(np.radians(g["dec"]))
    de_c = g["dec"] + pmde * dt
    g["sep"] = sep_arcsec(ra, dec, ra_c, de_c)
    g = g.sort_values("sep")
    b = g.iloc[0]
    if b["sep"] > 2.0:
        return {"dr4_match": False, "dr4_nearest_arcsec": round(float(b["sep"]), 2)}
    plx, eplx = b["parallax"], b["parallax_error"]
    mg = b["phot_g_mean_mag"] + 5 * np.log10(plx / 100) if plx and plx > 0 else np.nan
    return {"dr4_match": True, "dr4_source_id": int(b["source_id"]), "dr4_sep_arcsec": round(float(b["sep"]), 2),
            "dr4_g": b["phot_g_mean_mag"], "dr4_g_rp": b["phot_g_mean_mag"] - b["phot_rp_mean_mag"],
            "dr4_plx_mas": plx, "dr4_plx_snr": plx / eplx if eplx else np.nan, "dr4_abs_g": mg,
            "dr4_pm_arcsec_yr": b["pm"] / 1000 if pd.notna(b["pm"]) else np.nan, "dr4_ruwe": b["ruwe"]}


def near_ir(ra, dec, pm_arcsec_yr):
    out = {}
    r = (2 + abs(pm_arcsec_yr) * 8) / 3600
    for name, q in (
        ("ukidss", f"SELECT ra, dec, japermag3 AS j, mergedclass AS cls FROM ukidss_dr11plus.lassource "
                   f"WHERE q3c_radial_query(ra, dec, {ra}, {dec}, {r}) = 't'"),
        ("vhs", f"SELECT ra2000 AS ra, dec2000 AS dec, japermag3 AS j, mergedclass AS cls FROM vhs_dr5.vhs_cat_v3 "
                f"WHERE q3c_radial_query(ra2000, dec2000, {ra}, {dec}, {r}) = 't'"),
    ):
        d = tap(DL_TAP, q)
        if not d.empty:
            d = d[(d["j"] > 0) & (d["j"] < 25)]
        if not d.empty:
            d["sep"] = sep_arcsec(ra, dec, d["ra"], d["dec"])
            b = d.sort_values("sep").iloc[0]
            return {"nir_survey": name, "j_mag": round(float(b["j"]), 3), "nir_class": int(b["cls"]),
                    "nir_sep_arcsec": round(float(b["sep"]), 2)}
    r2 = (2 + abs(pm_arcsec_yr) * 17) / 3600
    d = tap(IRSA_TAP, f"SELECT ra, dec, j_m, ph_qual FROM fp_psc "
                      f"WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{r2}))=1")
    if not d.empty:
        d = d[d["j_m"].notna()]
    if not d.empty:
        d["sep"] = sep_arcsec(ra, dec, d["ra"], d["dec"])
        b = d.sort_values("sep").iloc[0]
        out = {"nir_survey": "2mass", "j_mag": float(b["j_m"]), "nir_class": np.nan,
               "nir_sep_arcsec": round(float(b["sep"]), 2), "j_qual": str(b["ph_qual"])[0]}
    return out


def ucd_locus(ucs_csv: Path) -> pd.DataFrame:
    """5th-95th percentile of J-W2 for known L/T/Y dwarfs in bins of W1-W2 (MKO J, else 2MASS J)."""
    u = pd.read_csv(ucs_csv, low_memory=False)
    j = pd.to_numeric(u["J_MKO"], errors="coerce").fillna(pd.to_numeric(u["J_2MASS"], errors="coerce"))
    w1, w2 = pd.to_numeric(u["W1"], errors="coerce"), pd.to_numeric(u["W2"], errors="coerce")
    d = pd.DataFrame({"w1w2": w1 - w2, "jw2": j - w2}).dropna()
    bins = np.arange(-0.2, 4.01, 0.2)
    d["bin"] = pd.cut(d["w1w2"], bins)
    g = d.groupby("bin", observed=True)["jw2"]
    loc = pd.DataFrame({"lo": g.quantile(0.05), "hi": g.quantile(0.95), "n": g.size()})
    loc["left"] = [b.left for b in loc.index]
    loc["right"] = [b.right for b in loc.index]
    return loc.reset_index(drop=True)


def locus_check(w1w2, jw2, loc):
    if pd.isna(jw2):
        return "no J"
    row = loc[(loc["left"] < w1w2) & (loc["right"] >= w1w2) & (loc["n"] >= 10)]
    if row.empty:
        return "no locus"
    lo, hi = float(row["lo"].iloc[0]), float(row["hi"].iloc[0])
    if jw2 < lo - 0.3:
        return f"too blue in J-W2 ({jw2:.2f} vs {lo:.2f}-{hi:.2f})"
    if jw2 > hi + 0.3:
        return f"too red in J-W2 ({jw2:.2f} vs {lo:.2f}-{hi:.2f})"
    return f"on the dwarf locus ({jw2:.2f} vs {lo:.2f}-{hi:.2f})"


def list_match(ra, dec, pm, lst: pd.DataFrame, tag: str):
    r = 3 + abs(pm) * 16
    s = sep_arcsec(ra, dec, lst["ra"].to_numpy(), lst["dec"].to_numpy())
    i = int(np.argmin(s))
    if s[i] <= r:
        return {f"{tag}_name": lst["name"].iloc[i], f"{tag}_spt": lst["spt"].iloc[i],
                f"{tag}_set": lst["set"].iloc[i], f"{tag}_sep_arcsec": round(float(s[i]), 1)}
    return {}


def load_spherex(path: Path) -> pd.DataFrame:
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    s = pd.read_csv(path)
    c = SkyCoord(s["ra_j2000"], s["dec_j2000"], unit=(u.hourangle, u.deg))
    return pd.DataFrame({"name": s["designation"], "ra": c.ra.deg, "dec": c.dec.deg,
                         "spt": s["spiff_autotype"], "set": s["dataset"]})


def load_karpov(path: Path) -> pd.DataFrame:
    k = pd.read_csv(path, sep="\t", comment="#", low_memory=False)
    k = k[pd.to_numeric(k["recno"], errors="coerce").notna()]
    return pd.DataFrame({"name": "Karpov2025 " + k["CWISE"].str.strip(),
                         "ra": pd.to_numeric(k["RA_ICRS"]), "dec": pd.to_numeric(k["DE_ICRS"]),
                         "spt": k["SpType"].str.strip(), "set": "unTimely mover"})


def verdict(r) -> str:
    spt = " ".join(str(r.get(k, "")) for k in ("spherex_spt", "karpov_spt") if isinstance(r.get(k), str))
    if r.get("dr4_match") and r.get("dr4_plx_snr", 0) >= 5:
        mg = r.get("dr4_abs_g", 0)
        if mg < 14.5:
            return "drop: Gaia DR4 parallax says ordinary star"
        if mg < 15.5 or spt.startswith("M"):
            return "late M: Gaia DR4 parallax says a nearby late-M dwarf (ultracool star, probably not a brown dwarf)"
        return "strong: Gaia DR4 parallax says nearby and faint enough for an L dwarf or later"
    if spt.startswith("M"):
        return "late M: listed elsewhere as a late-M dwarf"
    if spt.strip():
        return "strong: independently listed as an L/T/Y dwarf (candidate)"
    if r.get("nir_class") == 1:
        return "weak: extended in near-IR imaging (galaxy-like)"
    loc = str(r.get("jw2_check", ""))
    if loc.startswith("too"):
        return "weak: J-W2 off the brown dwarf locus"
    if loc.startswith("on the"):
        return "keep: colours consistent with a brown dwarf"
    return "keep: no extra information"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fields", nargs="+", required=True)
    ap.add_argument("--notes-root", required=True)
    ap.add_argument("--ucs", default="data/raw/refs/ultracoolsheet_v2.1.0_main.csv")
    ap.add_argument("--spherex", required=True)
    ap.add_argument("--karpov", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    loc = ucd_locus(Path(a.ucs))
    lists = {"spherex": load_spherex(Path(a.spherex)), "karpov": load_karpov(Path(a.karpov))}
    rows = []
    for f in a.fields:
        v = pd.read_csv(Path(a.notes_root) / f / "vet_notes.csv")
        v = v[v["auto_label"].isin(["lead", "check"])]
        for _, x in v.iterrows():
            rows.append({"field": f, "rank": x["rank"], "auto_label": x["auto_label"], "source_name": x["source_name"],
                         "ra_deg": x["ra_deg"], "dec_deg": x["dec_deg"], "w2mpro": x["w2mpro"], "w1w2": x["w1w2"],
                         "pm_arcsec_yr": x["pm_arcsec_yr"], "h_w2": x["h_w2"]})

    def work(r):
        r = dict(r)
        r.update(gaia_dr4(r["ra_deg"], r["dec_deg"], r["pm_arcsec_yr"]))
        r.update(near_ir(r["ra_deg"], r["dec_deg"], r["pm_arcsec_yr"]))
        r["j_w2"] = r["j_mag"] - r["w2mpro"] if "j_mag" in r else np.nan
        r["jw2_check"] = locus_check(r["w1w2"], r["j_w2"], loc)
        for tag, lst in lists.items():
            r.update(list_match(r["ra_deg"], r["dec_deg"], r["pm_arcsec_yr"], lst, tag))
        r["verdict"] = verdict(r)
        return r

    with cf.ThreadPoolExecutor(10) as ex:
        res = list(ex.map(work, rows))
    out = pd.DataFrame(res)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(a.out, index=False)
    print(out.groupby(["field", "verdict"]).size().to_string())


if __name__ == "__main__":
    main()
