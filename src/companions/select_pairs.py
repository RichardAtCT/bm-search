"""Step 4: apply cuts to channel A (CatWISE) and channel B (Gaia DR4) pairs.

Reads raw IRSA joins (data/raw/companions/irsa/{pairs|control}_*.parquet), Gaia hosts and the
Gaia co-mover pool; writes data/derived/companions/{kind}_A.parquet and {kind}_B.parquet with
every row and boolean cut columns, plus pass_all. Cut values live in CUTS (frozen via prereg).
"""
from __future__ import annotations
import argparse, glob
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from comp_common import REPO, load_gaia, move_deg, GAIA_DR4_JYEAR, CATWISE_JYEAR, pm_arcsec_yr_to_mas_yr

CUTS = {
    # channel A
    "A_pm_snr_min": 5.0,
    "A_w2_max": 16.5,
    "A_self_arcsec": 3.0,          # CatWISE rows this close to the host are the host
    "A_mw2_min": 9.5,
    "A_w1w2_min": 0.2,
    "A_gaia_match_arcsec": 2.0,
    "A_gaia_star_mg_max": 15.5,    # Gaia counterpart brighter than this M_G (host distance) = ordinary star
    # channel B
    "B_host_pm_min": 50.0,
    "B_tol_mas_yr": 10.0, "B_tol_frac": 0.1,
    "B_plx_nsig": 3.0, "B_plx_frac": 0.1,
    "B_sep_min_arcsec": 2.0,
    "B_mg_min": 15.5,
    "radius_au": 10000.0, "radius_cap_arcsec": 1200.0,
}


def dist_mod(plx_mas):
    return 5 * np.log10(100.0 / plx_mas)  # m - M


def channel_A(kind: str, hosts: pd.DataFrame, pool: pd.DataFrame, C=CUTS) -> pd.DataFrame:
    fs = sorted(glob.glob(str(REPO / f"data/raw/companions/irsa/{kind}_*.parquet")))
    a = pd.concat([pd.read_parquet(f) for f in fs if pd.read_parquet(f).shape[0]], ignore_index=True)
    h = hosts.set_index("source_id")
    hid = a.host_source_id.values
    a["host_plx_mas"] = h.parallax.reindex(hid).values
    a["host_ra"] = h.ra.reindex(hid).values; a["host_dec"] = h.dec.reindex(hid).values
    a["host_pmra_mas_yr"] = h.pmra.reindex(hid).values; a["host_pmdec_mas_yr"] = h.pmdec.reindex(hid).values
    a["host_g"] = h.phot_g_mean_mag.reindex(hid).values
    hra, hdec = move_deg(a.host_ra, a.host_dec, a.host_pmra_mas_yr, a.host_pmdec_mas_yr, GAIA_DR4_JYEAR, CATWISE_JYEAR)
    if kind == "control":
        hdec = np.where(hdec > 80, hdec - 1.0, hdec + 1.0)
    a["sep_arcsec"] = SkyCoord(hra, hdec, unit="deg").separation(SkyCoord(a.ra.values, a.dec.values, unit="deg")).arcsec
    a["sep_au"] = a.sep_arcsec * 1000 / a.host_plx_mas
    a["pmra_mas_yr"] = pm_arcsec_yr_to_mas_yr(a.pmra); a["pmdec_mas_yr"] = pm_arcsec_yr_to_mas_yr(a.pmdec)
    a["sigpmra_mas_yr"] = pm_arcsec_yr_to_mas_yr(a.sigpmra); a["sigpmdec_mas_yr"] = pm_arcsec_yr_to_mas_yr(a.sigpmdec)
    pm = np.hypot(a.pmra_mas_yr, a.pmdec_mas_yr)
    sig = np.sqrt((a.pmra_mas_yr * a.sigpmra_mas_yr) ** 2 + (a.pmdec_mas_yr * a.sigpmdec_mas_yr) ** 2) / np.maximum(pm, 1e-9)
    a["pm_snr"] = pm / sig
    a["w1w2"] = a.w1mpro - a.w2mpro
    a["M_W2"] = a.w2mpro - dist_mod(a.host_plx_mas)
    # Gaia counterpart from the co-mover pool (both at 2017.5)
    cra, cdec = move_deg(a.ra, a.dec, a.pmra_mas_yr, a.pmdec_mas_yr, CATWISE_JYEAR, GAIA_DR4_JYEAR)
    cp = SkyCoord(pool.ra.values, pool.dec.values, unit="deg")
    idx, d2, _ = SkyCoord(cra, cdec, unit="deg").match_to_catalog_sky(cp)
    has = d2.arcsec < C["A_gaia_match_arcsec"]
    a["gaia_source_id"] = np.where(has, pool.source_id.values[idx], -1)
    a["gaia_g"] = np.where(has, pool.phot_g_mean_mag.values[idx], np.nan)
    a["gaia_plx_mas"] = np.where(has, pool.parallax.values[idx], np.nan)
    a["M_G"] = a.gaia_g - dist_mod(a.host_plx_mas)
    a["c_snr"] = a.pm_snr >= C["A_pm_snr_min"]
    a["c_w2"] = a.w2mpro <= C["A_w2_max"]
    a["c_notself"] = a.sep_arcsec > C["A_self_arcsec"]
    a["c_ucd"] = (a.M_W2 >= C["A_mw2_min"]) & (a.w1w2 >= C["A_w1w2_min"])
    a["c_notstar"] = ~(a.M_G < C["A_gaia_star_mg_max"])
    a["pass_all"] = a.c_snr & a.c_w2 & a.c_notself & a.c_ucd & a.c_notstar
    return a


def channel_B(kind: str, hosts: pd.DataFrame, pool: pd.DataFrame, C=CUTS) -> pd.DataFrame:
    h = hosts[np.hypot(hosts.pmra, hosts.pmdec) >= C["B_host_pm_min"]].reset_index(drop=True)
    hra, hdec = h.ra.values, h.dec.values
    if kind == "control":
        hdec = np.where(hdec > 80, hdec - 1.0, hdec + 1.0)
    rad = np.minimum(C["radius_au"] / 1000 * h.parallax.values, C["radius_cap_arcsec"])
    ch = SkyCoord(hra, hdec, unit="deg"); cp = SkyCoord(pool.ra.values, pool.dec.values, unit="deg")
    out = []
    edges = [0, 150, 300, 600, 1200.0001]
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = np.where((rad > lo) & (rad <= hi))[0]
        if not len(sel):
            continue
        i1, i2, d, _ = cp.search_around_sky(ch[sel], hi * u.arcsec)
        hidx = sel[i1]
        keep = d.arcsec <= rad[hidx]
        out.append(pd.DataFrame({"hi": hidx[keep], "pi": i2[keep], "sep_arcsec": d.arcsec[keep]}))
    m = pd.concat(out, ignore_index=True)
    hh, pp = h.iloc[m.hi.values].reset_index(drop=True), pool.iloc[m.pi.values].reset_index(drop=True)
    b = pd.DataFrame({"host_source_id": hh.source_id, "gaia_source_id": pp.source_id, "sep_arcsec": m.sep_arcsec,
                      "ra": pp.ra, "dec": pp.dec, "host_plx_mas": hh.parallax, "host_g": hh.phot_g_mean_mag,
                      "host_pmra_mas_yr": hh.pmra, "host_pmdec_mas_yr": hh.pmdec,
                      "pmra_mas_yr": pp.pmra, "pmdec_mas_yr": pp.pmdec, "plx_mas": pp.parallax,
                      "plx_err_mas": pp.parallax_error, "host_plx_err_mas": hh.parallax_error,
                      "g": pp.phot_g_mean_mag, "bp_rp": pp.phot_bp_mean_mag - pp.phot_rp_mean_mag, "ruwe": pp.ruwe})
    b = b[b.gaia_source_id != b.host_source_id]
    b["sep_au"] = b.sep_arcsec * 1000 / b.host_plx_mas
    tol_ra = C["B_tol_mas_yr"] + C["B_tol_frac"] * b.host_pmra_mas_yr.abs()
    tol_de = C["B_tol_mas_yr"] + C["B_tol_frac"] * b.host_pmdec_mas_yr.abs()
    b["c_pm"] = ((b.pmra_mas_yr - b.host_pmra_mas_yr).abs() < tol_ra) & ((b.pmdec_mas_yr - b.host_pmdec_mas_yr).abs() < tol_de)
    b = b[b.c_pm].copy()
    plx_ok = (b.plx_mas - b.host_plx_mas).abs() < C["B_plx_nsig"] * np.hypot(b.plx_err_mas, b.host_plx_err_mas) + C["B_plx_frac"] * b.host_plx_mas
    b["c_plx"] = b.plx_mas.isna() | plx_ok
    b["c_sep"] = b.sep_arcsec >= C["B_sep_min_arcsec"]
    b["M_G"] = b.g - dist_mod(b.host_plx_mas)
    b["c_ucd"] = b.M_G >= C["B_mg_min"]
    b["pass_all"] = b.c_pm & b.c_plx & b.c_sep & b.c_ucd
    return b


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--kind", default="pairs", choices=["pairs", "control"])
    ap.add_argument("--channels", default="AB")
    a = ap.parse_args()
    hosts, pool = load_gaia("hosts"), load_gaia("pool")
    out = REPO / "data/derived/companions"; out.mkdir(parents=True, exist_ok=True)
    if "A" in a.channels:
        A = channel_A(a.kind, hosts, pool); A.to_parquet(out / f"{a.kind}_A.parquet")
        print("A rows", len(A), "pass", int(A.pass_all.sum()))
    if "B" in a.channels:
        B = channel_B(a.kind, hosts, pool); B.to_parquet(out / f"{a.kind}_B.parquet")
        print("B rows", len(B), "pass", int(B.pass_all.sum()))


if __name__ == "__main__":
    main()
