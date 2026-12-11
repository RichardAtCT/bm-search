"""Step 2: truth list of known wide ultracool companions, tied to Gaia DR4 hosts.

Sources: UltracoolSheet v2.1.0 (has_higher_mass_companion != 'N') and
Rothermich et al. 2024 (AJ 167, 253; arXiv:2403.04592) Table 1, high-probability
CWISE companions. Positions: UltracoolSheet at J2000.0 (ra/dec_j2000_formula);
Rothermich names are CatWISE designations (epoch MJD 57170 = 2015.4).
Each companion is tied to the host-sample star (parallax > 10 mas, S/N > 10) that sits
nearest the listed separation with a loosely consistent motion. split = 'tune' if the host's
HEALPix level-12 index (source_id // 2**35) is even, 'heldout' if odd. (Plain source_id parity,
as first scoped, is ~97% even in DR4, so it cannot split the list.)
"""
from __future__ import annotations
import re
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from comp_common import REPO, load_hosts, move_deg, GAIA_DR4_JYEAR, CATWISE_JYEAR

DESIG = re.compile(r"J(\d{2})(\d{2})(\d{2}\.\d+)([+-])(\d{2})(\d{2})(\d{2}\.\d+)")


def desig_to_deg(name: str):
    m = DESIG.search(name)
    if not m:
        return np.nan, np.nan
    h, mi, s, sg, d, dm, ds = m.groups()
    ra = 15 * (int(h) + int(mi) / 60 + float(s) / 3600)
    dec = (int(d) + int(dm) / 60 + float(ds) / 3600) * (1 if sg == "+" else -1)
    return ra, dec


def load_ucs() -> pd.DataFrame:
    d = pd.read_csv(REPO / "data/raw/refs/ultracoolsheet_v2.1.0_main.csv", low_memory=False)
    c = d[d.has_higher_mass_companion.notna() & (d.has_higher_mass_companion != "N")]
    spt = c.spt_opt.fillna(c.spt_ir)
    return pd.DataFrame({
        "name": c.name, "host_name": c.has_higher_mass_companion, "sep_listed_arcsec": c.sep_companion,
        "spt": spt, "sptnum": c.sptnum_formula, "ra_deg": c.ra_j2000_formula, "dec_deg": c.dec_j2000_formula,
        "epoch_jyear": 2000.0, "pmra_mas_yr": c.pmra_formula, "pmdec_mas_yr": c.pmdec_formula,
        "w2_lit": c.W2, "ref": "UltracoolSheet"})


def load_rothermich() -> pd.DataFrame:
    tex = (REPO / "data/raw/refs/rothermich2024_arxiv2403.04592_main.tex").read_text()
    start = tex.index(r"\label{table: 3}")
    body = tex[tex.index(r"\startdata", start): tex.index(r"\enddata", start)]
    rows, host = [], None
    for line in body.split("\\\\"):
        cells = [x.strip() for x in line.replace(r"\hline", "").split("&")]
        if len(cells) < 10 or not cells[0]:
            continue
        name = cells[0].replace("\\startdata", "").strip()
        if not name.startswith("CWISE"):
            host = name
            continue
        ra, dec = desig_to_deg(name)
        def pm(cell):
            try:
                return float(cell.split("$")[0])
            except ValueError:
                return np.nan
        try:
            sep = float(cells[-3].replace(",", ""))
        except ValueError:
            sep = np.nan
        rows.append({"name": name, "host_name": host, "sep_listed_arcsec": sep,
                     "spt": cells[1], "sptnum": np.nan, "ra_deg": ra, "dec_deg": dec,
                     "epoch_jyear": CATWISE_JYEAR, "pmra_mas_yr": pm(cells[3]), "pmdec_mas_yr": pm(cells[4]),
                     "w2_lit": np.nan, "ref": "Rothermich2024"})
    return pd.DataFrame(rows)


def sptnum_from_text(s: str) -> float:
    m = re.search(r"([MLTY])\s*(\d+(?:\.\d+)?)", str(s))
    if not m:
        return np.nan
    return {"M": 0, "L": 10, "T": 20, "Y": 30}[m.group(1)] + float(m.group(2))


def main():
    ucs, rot = load_ucs(), load_rothermich()
    # drop Rothermich rows already in UltracoolSheet (within 5")
    cu = SkyCoord(*move_deg(ucs.ra_deg, ucs.dec_deg, ucs.pmra_mas_yr.fillna(0), ucs.pmdec_mas_yr.fillna(0), 2000.0, CATWISE_JYEAR), unit="deg")
    cr = SkyCoord(rot.ra_deg.values, rot.dec_deg.values, unit="deg")
    _, d2, _ = cr.match_to_catalog_sky(cu)
    rot = rot[d2.arcsec > 5]
    t = pd.concat([ucs, rot], ignore_index=True)
    t["sptnum"] = t.sptnum.where(t.sptnum.notna(), t.spt.map(sptnum_from_text))
    hosts = load_hosts()
    ra_h, dec_h = move_deg(t.ra_deg, t.dec_deg, t.pmra_mas_yr.fillna(0), t.pmdec_mas_yr.fillna(0),
                           t.epoch_jyear, GAIA_DR4_JYEAR)
    ct = SkyCoord(ra_h, dec_h, unit="deg")
    ch = SkyCoord(hosts.ra.values, hosts.dec.values, unit="deg")
    idx_t, idx_h, d2d, _ = ch.search_around_sky(ct, 1500 * u.arcsec)
    m = pd.DataFrame({"t": idx_t, "h": idx_h, "sep_arcsec": d2d.arcsec})
    m = m[m.sep_arcsec > 0.3]
    m = m.join(t[["sep_listed_arcsec", "pmra_mas_yr", "pmdec_mas_yr"]], on="t")
    hh = hosts.iloc[m.h.values]
    dpm = np.hypot(m.pmra_mas_yr.values - hh.pmra.values, m.pmdec_mas_yr.values - hh.pmdec.values)
    hpm = np.hypot(hh.pmra.values, hh.pmdec.values)
    ok_pm = np.isnan(dpm) | (dpm < 100 + 0.3 * hpm)
    sl = m.sep_listed_arcsec.values
    ok_sep = np.isnan(sl) | (np.abs(m.sep_arcsec.values - sl) < 5 + 0.1 * sl)
    m = m[ok_pm & ok_sep].copy()
    m["dsep"] = np.abs(m.sep_arcsec - m.sep_listed_arcsec.fillna(m.sep_arcsec))
    m = m.sort_values("dsep").drop_duplicates("t")
    hsid = pd.Series(pd.NA, index=t.index, dtype="Int64")
    hsid.loc[m.t.values] = pd.array(hosts.source_id.values[m.h.values], dtype="Int64")
    t["host_source_id"] = hsid
    t["sep_arcsec"] = np.nan
    t.loc[m.t.values, "sep_arcsec"] = m.sep_arcsec.values
    h = hosts.set_index("source_id")
    for col, src in [("host_plx_mas", "parallax"), ("host_pmra_mas_yr", "pmra"), ("host_pmdec_mas_yr", "pmdec"),
                     ("host_g", "phot_g_mean_mag")]:
        t[col] = t.host_source_id.map(lambda s: h[src].get(s, np.nan) if pd.notna(s) else np.nan)
    t["host_pm_mas_yr"] = np.hypot(t.host_pmra_mas_yr, t.host_pmdec_mas_yr)
    t["sep_au"] = t.sep_arcsec * 1000 / t.host_plx_mas
    t["split"] = np.where(t.host_source_id.isna(), "nohost",
                          np.where(((t.host_source_id.fillna(0) // 2**35) % 2 == 0).to_numpy(bool), "tune", "heldout"))
    out = REPO / "data/derived/companions"; out.mkdir(parents=True, exist_ok=True)
    t.to_csv(out / "truth_pairs.csv", index=False)
    print(t.groupby(["ref", "split"]).size())
    print("in scope (host found, sep>=5\", host pm>=100):",
          ((t.split != "nohost") & (t.sep_arcsec >= 5) & (t.host_pm_mas_yr >= 100)).sum())


if __name__ == "__main__":
    main()
