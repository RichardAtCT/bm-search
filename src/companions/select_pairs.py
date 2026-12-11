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
    "A_pm_snr_min": 8.0,           # tuned 2026-12-11 (scope said 5; control showed chance pairs dominate below 8)
    "A_sep_max_arcsec": 300.0,
    "A_pmz_max": 3.0,              # motion difference / sqrt(sigma^2 + sys^2 + (frac*host pm)^2), per axis summed
    "A_pm_sys_mas_yr": 20.0, "A_pm_frac": 0.1,
    "A_cmd_a": 11.8, "A_cmd_b": 1.5,   # M_W2 <= a + b*(W1-W2): rejects sources too faint for their colour
    "A_w2_max": 16.5,
    "A_host_abs_b_min": 10.0,
    "A_ext_w1w2_min": 0.6, "A_ext_pm_snr_min": 5.0,  # extended list: red sources with 5 <= motion S/N < 8 (lower purity)      # Galactic plane: chance pairs ~= real pairs (control), 86% of raw passes
    "A_self_arcsec": 3.0,          # CatWISE rows this close to the host are the host
    "A_mw2_min": 9.5,
    "A_w1w2_min": 0.15,
    "A_gaia_match_arcsec": 2.0,
    "A_gaia_star_mg_max": 15.5,    # Gaia counterpart brighter than this M_G (host distance) = ordinary star
    # channel B
    "B_host_pm_min": 50.0,
    "B_tol_mas_yr": 10.0, "B_tol_frac": 0.1,
    "B_sep_min_arcsec": 2.0,
    "B_mg_min": 15.5,
    "B_ruwe_max": 1.4,             # tuned 2026-12-11 on tuning half + control: kills spurious faint solutions
    "B_plx_snr_min": 10.0,
    "B_plx_z_max": 3.0,            # |plx - host plx| / combined error
    "B_bp_rp_min": 2.5,            # or BP-RP missing
    "B_sep_max_arcsec": 300.0,     # chance pairs grow with area; 22/32 tuning hits kept
    "radius_au": 10000.0, "radius_cap_arcsec": 1200.0,
}


def dist_mod(plx_mas):
    return 5 * np.log10(100.0 / plx_mas)  # m - M


def channel_A(kind: str, hosts: pd.DataFrame, pool: pd.DataFrame, C=CUTS) -> pd.DataFrame:
    """One IRSA pixel file at a time (memory). Keeps rows inside the separation cap plus
    every row around truth-list hosts, so misses can be explained."""
    fs = sorted(glob.glob(str(REPO / f"data/raw/companions/irsa/{kind}_*.parquet")))
    tp = REPO / "data/derived/companions/truth_pairs.csv"
    keep_hosts = set(pd.read_csv(tp, dtype={"host_source_id": "Int64"}).host_source_id.dropna().astype("int64")) if tp.exists() else set()
    hosts = hosts.set_index("source_id", drop=False)
    pool_c = SkyCoord(pool.ra.values, pool.dec.values, unit="deg")
    parts = []
    for f in fs:
        a = pd.read_parquet(f)
        if a.empty:
            continue
        a = _channel_A_rows(a, kind, hosts, pool, pool_c, C)
        parts.append(a[(a.c_sep & a.c_notself & a.c_w2) | a.host_source_id.isin(keep_hosts)])
    return pd.concat(parts, ignore_index=True)


def _channel_A_rows(a, kind, h, pool, cp, C):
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
    idx, d2, _ = SkyCoord(cra, cdec, unit="deg").match_to_catalog_sky(cp)
    has = d2.arcsec < C["A_gaia_match_arcsec"]
    a["gaia_source_id"] = np.where(has, pool.source_id.values[idx], -1)
    a["gaia_g"] = np.where(has, pool.phot_g_mean_mag.values[idx], np.nan)
    a["gaia_plx_mas"] = np.where(has, pool.parallax.values[idx], np.nan)
    a["M_G"] = a.gaia_g - dist_mod(a.host_plx_mas)
    hpm = np.hypot(a.host_pmra_mas_yr, a.host_pmdec_mas_yr)
    s2x = a.sigpmra_mas_yr**2 + C["A_pm_sys_mas_yr"]**2 + (C["A_pm_frac"] * hpm)**2
    s2y = a.sigpmdec_mas_yr**2 + C["A_pm_sys_mas_yr"]**2 + (C["A_pm_frac"] * hpm)**2
    a["pmz"] = np.sqrt((a.pmra_mas_yr - a.host_pmra_mas_yr)**2 / s2x + (a.pmdec_mas_yr - a.host_pmdec_mas_yr)**2 / s2y)
    a["c_pmz"] = a.pmz < C["A_pmz_max"]
    a["c_snr"] = a.pm_snr >= C["A_pm_snr_min"]
    a["c_w2"] = a.w2mpro <= C["A_w2_max"]
    a["c_notself"] = a.sep_arcsec > C["A_self_arcsec"]
    a["c_sep"] = a.sep_arcsec <= C["A_sep_max_arcsec"]
    a["host_abs_b_deg"] = np.abs(SkyCoord(a.host_ra.values, a.host_dec.values, unit="deg").galactic.b.deg)
    a["c_lat"] = a.host_abs_b_deg >= C["A_host_abs_b_min"]
    a["c_ucd"] = (a.M_W2 >= C["A_mw2_min"]) & (a.w1w2 >= C["A_w1w2_min"])
    a["c_cmd"] = a.M_W2 <= C["A_cmd_a"] + C["A_cmd_b"] * a.w1w2
    a["c_notstar"] = ~(a.M_G < C["A_gaia_star_mg_max"])
    base = a.c_lat & a.c_w2 & a.c_notself & a.c_sep & a.c_pmz & a.c_ucd & a.c_cmd & a.c_notstar
    a["pass_ext"] = base & ~a.c_snr & (a.w1w2 >= C["A_ext_w1w2_min"]) & (a.pm_snr >= C["A_ext_pm_snr_min"])
    a["pass_all"] = a.c_lat & a.c_snr & a.c_w2 & a.c_notself & a.c_sep & a.c_pmz & a.c_ucd & a.c_cmd & a.c_notstar
    return a


def channel_B(kind: str, hosts: pd.DataFrame, pool: pd.DataFrame, C=CUTS) -> pd.DataFrame:
    h = hosts[np.hypot(hosts.pmra, hosts.pmdec) >= C["B_host_pm_min"]].reset_index(drop=True)
    hra, hdec = h.ra.values, h.dec.values
    if kind == "control":
        hdec = np.where(hdec > 80, hdec - 1.0, hdec + 1.0)
    rad = np.minimum(C["radius_au"] / 1000 * h.parallax.values, C["radius_cap_arcsec"])
    def unit(ra, dec):
        ra, dec = np.radians(ra), np.radians(dec)
        return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]
    uh, up = unit(hra, hdec), unit(pool.ra.values, pool.dec.values)
    chunk = (h.source_id.values // 2**53)  # host's HEALPix level-3 pixel (memory: one pixel at a time)
    out = []
    edges = [0, 150, 300, 600, 1200.0001]
    for pix in np.unique(chunk):
        hs = np.where(chunk == pix)[0]
        cen = uh[hs].mean(0); cen /= np.linalg.norm(cen)
        rmax = np.degrees(np.arccos(np.clip(uh[hs] @ cen, -1, 1))).max() + C["radius_cap_arcsec"] / 3600 + 0.05
        ps = np.where(up @ cen > np.cos(np.radians(rmax)))[0]
        if not len(ps):
            continue
        cp = SkyCoord(pool.ra.values[ps], pool.dec.values[ps], unit="deg")
        for lo, hi in zip(edges[:-1], edges[1:]):
            sel = hs[(rad[hs] > lo) & (rad[hs] <= hi)]
            if not len(sel):
                continue
            i1, i2, d, _ = cp.search_around_sky(SkyCoord(hra[sel], hdec[sel], unit="deg"), hi * u.arcsec)
            hidx = sel[i1]
            pidx = ps[i2]
            dra = np.abs(pool.pmra.values[pidx] - h.pmra.values[hidx])
            dde = np.abs(pool.pmdec.values[pidx] - h.pmdec.values[hidx])
            keep = ((d.arcsec <= rad[hidx]) & (dra < C["B_tol_mas_yr"] + C["B_tol_frac"] * np.abs(h.pmra.values[hidx]))
                    & (dde < C["B_tol_mas_yr"] + C["B_tol_frac"] * np.abs(h.pmdec.values[hidx])))
            out.append(pd.DataFrame({"hi": hidx[keep], "pi": pidx[keep], "sep_arcsec": d.arcsec[keep]}))
            del i1, i2, d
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
    b["plx_snr"] = b.plx_mas / b.plx_err_mas
    b["plx_z"] = (b.plx_mas - b.host_plx_mas) / np.hypot(b.plx_err_mas, b.host_plx_err_mas)
    b["c_plx"] = (b.plx_snr >= C["B_plx_snr_min"]) & (b.plx_z.abs() < C["B_plx_z_max"])
    b["c_ruwe"] = b.ruwe < C["B_ruwe_max"]
    b["c_colour"] = b.bp_rp.isna() | (b.bp_rp >= C["B_bp_rp_min"])
    b["c_sep"] = (b.sep_arcsec >= C["B_sep_min_arcsec"]) & (b.sep_arcsec <= C["B_sep_max_arcsec"])
    b["M_G"] = b.g - dist_mod(b.host_plx_mas)
    b["c_ucd"] = b.M_G >= C["B_mg_min"]
    b["pass_all"] = b.c_pm & b.c_plx & b.c_ruwe & b.c_colour & b.c_sep & b.c_ucd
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
