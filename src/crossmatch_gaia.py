"""Step 3: cross-match pre-filtered CatWISE sources to Gaia at a shared epoch.

The Gaia table and its epoch come from config (archives.gaia_table, epochs.gaia_jyear):
DR3 is at J2016.0, DR4 (v4) at J2017.5. CatWISE motion-fit positions (ra_pm, dec_pm)
are at MJD 57170 (J2015.40) and are moved by their own motions (arcsec/yr) to the
Gaia epoch before matching. Gaia motions are mas/yr and are
converted explicitly (common.mas_to_arcsec).

Output: data/derived/<field>/xmatch.parquet = catwise.parquet + gaia_* columns,
gaia_sep_arcsec, gaia_pm_mismatch.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

import common as C

GAIA_COLUMNS = [
    "source_id", "ra", "dec", "ref_epoch", "parallax", "parallax_error",
    "pmra", "pmdec", "pmra_error", "pmdec_error",
    "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "ruwe",
]
GAIA_RENAME = {
    "source_id": "gaia_source_id", "ra": "gaia_ra_deg", "dec": "gaia_dec_deg",
    "ref_epoch": "gaia_ref_epoch_jyear",
    "parallax": "gaia_plx_mas", "parallax_error": "gaia_plx_err_mas",
    "pmra": "gaia_pmra_mas_yr", "pmdec": "gaia_pmdec_mas_yr",
    "pmra_error": "gaia_pmra_err_mas_yr", "pmdec_error": "gaia_pmdec_err_mas_yr",
    "phot_g_mean_mag": "gaia_g", "phot_bp_mean_mag": "gaia_bp", "phot_rp_mean_mag": "gaia_rp",
    "ruwe": "gaia_ruwe",
}


# Gaia DR4 only: True where DR4 marks the astrometric solution unreliable
DR4_EXTRA = {"unreliable_astrometry": "gaia_unreliable_astrometry"}


def gaia_columns(cfg: dict) -> list[str]:
    cols = list(GAIA_COLUMNS)
    if "dr4" in cfg["archives"]["gaia_table"].lower():
        cols += list(DR4_EXTRA)
    return cols


def build_query(cfg: dict, field: dict, tile: dict) -> str:
    r = field["radius_deg"]  # callers pass C.query_field(field), already padded
    return (
        f"SELECT {', '.join(gaia_columns(cfg))} FROM {cfg['archives']['gaia_table']} "
        f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {field['ra_deg']}, "
        f"{field['dec_deg']}, {r})) = 1 AND {C.ra_box_condition('ra', 'dec', tile)}"
    )


def fetch_gaia(cfg: dict, field: dict) -> pd.DataFrame:
    qf = C.query_field(field)
    tiles = C.field_tiles(qf, cfg["query"]["tile_deg"])
    parts = []
    for i, t in enumerate(tiles):
        q = build_query(cfg, qf, t)
        parts.append(C.cached_query(cfg["archives"].get("gaia_cache_kind", "gaia"), q, lambda q=q: C.tap_query(cfg["archives"]["gaia_tap"], q, sync_ok=False),
                                    name=f"{field['name']}_{i:03d}"))
        print(f"  gaia tile {i + 1}/{len(tiles)}: {len(parts[-1])} rows", flush=True)
    g = pd.concat(parts, ignore_index=True).drop_duplicates("source_id")
    g = g.rename(columns={**GAIA_RENAME, **DR4_EXTRA})
    if "gaia_unreliable_astrometry" in g:
        g["gaia_unreliable_astrometry"] = g["gaia_unreliable_astrometry"].astype("boolean").fillna(False).astype(bool)
    return g


def crossmatch(cw: pd.DataFrame, gaia: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    ep = cfg["epochs"]
    xm = cfg["crossmatch"]
    dt_yr = ep["gaia_jyear"] - C.mjd_to_jyear(ep["catwise_mjd"])
    ra_ep, dec_ep = C.propagate(cw["ra_deg"], cw["dec_deg"],
                              cw["pmra_arcsec_yr"], cw["pmdec_arcsec_yr"], dt_yr)
    out = cw.copy()
    out["ra_gaia_ep_deg"], out["dec_gaia_ep_deg"] = ra_ep, dec_ep
    if len(gaia) and not np.allclose(gaia["gaia_ref_epoch_jyear"].dropna(), ep["gaia_jyear"]):
        raise ValueError("Gaia ref_epoch differs from config epochs.gaia_jyear")
    idx, sep = C.nearest_match(ra_ep, dec_ep, gaia["gaia_ra_deg"], gaia["gaia_dec_deg"],
                               xm["gaia_radius_arcsec"])
    has = idx >= 0
    for col in GAIA_RENAME.values():
        if col == "gaia_source_id":  # int64 ids must not pass through float64
            ids = pd.array([None] * len(out), dtype="Int64")
            ids[has] = gaia[col].astype("int64").to_numpy()[idx[has]]
            out[col] = ids
            continue
        vals = np.full(len(out), np.nan)
        vals[has] = gaia[col].astype(float).to_numpy()[idx[has]]
        out[col] = vals
    if "gaia_unreliable_astrometry" in gaia:
        flag = np.zeros(len(out), bool)
        flag[has] = gaia["gaia_unreliable_astrometry"].to_numpy(bool)[idx[has]]
        out["gaia_unreliable_astrometry"] = flag
    out["gaia_match"] = has
    out["gaia_sep_arcsec"] = sep

    # motion consistency (both in arcsec/yr)
    g_pmra = C.mas_to_arcsec(out["gaia_pmra_mas_yr"].astype(float))
    g_pmdec = C.mas_to_arcsec(out["gaia_pmdec_mas_yr"].astype(float))
    dpm_arcsec_yr = np.hypot(out["pmra_arcsec_yr"] - g_pmra, out["pmdec_arcsec_yr"] - g_pmdec)
    sig = np.hypot(np.hypot(out["sig_pmra_arcsec_yr"], out["sig_pmdec_arcsec_yr"]),
                   np.hypot(C.mas_to_arcsec(out["gaia_pmra_err_mas_yr"].astype(float)),
                            C.mas_to_arcsec(out["gaia_pmdec_err_mas_yr"].astype(float))))
    out["gaia_dpm_arcsec_yr"] = dpm_arcsec_yr
    out["gaia_pm_mismatch"] = has & np.isfinite(dpm_arcsec_yr) & \
        (dpm_arcsec_yr > np.maximum(xm["pm_mismatch_arcsec_yr"], xm["pm_mismatch_nsigma"] * sig))
    out["gaia_pm_total_arcsec_yr"] = np.hypot(g_pmra, g_pmdec)
    (out["bright_nb_g"], out["bright_nb_sep_arcsec"], out["bright_nb_ratio"],
     out["bright_nb_pmra_mas_yr"], out["bright_nb_pmdec_mas_yr"]) = bright_neighbour(out, gaia, cfg)
    return out


def halo_radius_arcsec(g_mag, cfg: dict):
    """Radius within which a Gaia star of magnitude G can corrupt WISE photometry and
    motions of a faint neighbour: r0 at G = g_ref, growing x10 per 5 mag brighter."""
    bn = cfg["crossmatch"]
    return bn["halo_r0_arcsec"] * 10 ** (0.2 * (bn["halo_g_ref"] - np.asarray(g_mag, float)))


def bright_neighbour(out: pd.DataFrame, gaia: pd.DataFrame, cfg: dict):
    """For each source: G, separation and sep/halo_radius of the worst bright Gaia
    neighbour (G <= halo_g_max), not counting the source's own Gaia match.
    ratio < 1 means the source sits inside that star's halo. NaN = none nearby.
    Also returns that neighbour's Gaia motion (mas/yr), for the co-moving companion test."""
    n = len(out)
    g_out = np.full(n, np.nan)
    sep_out = np.full(n, np.nan)
    ratio = np.full(n, np.nan)
    pmra_out = np.full(n, np.nan)
    pmdec_out = np.full(n, np.nan)
    bn = cfg["crossmatch"]
    b = gaia[gaia["gaia_g"].astype(float) <= bn["halo_g_max"]].reset_index(drop=True)
    if not len(b) or not n:
        return g_out, sep_out, ratio, pmra_out, pmdec_out
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    cs = SkyCoord(out["ra_gaia_ep_deg"].to_numpy(float) * u.deg, out["dec_gaia_ep_deg"].to_numpy(float) * u.deg)
    # search in 1-mag bins of G, each with its own radius: one radius for all would make
    # a single very bright star (DR4 includes G < 3 stars) pair every faint star with
    # every source within a degree, and runs out of memory
    gb = b["gaia_g"].to_numpy(float)
    bins = np.floor(np.clip(gb, -2, None))
    pieces = []
    for v in np.unique(bins):
        k = np.where(bins == v)[0]
        cb = SkyCoord(b["gaia_ra_deg"].to_numpy(float)[k] * u.deg, b["gaia_dec_deg"].to_numpy(float)[k] * u.deg)
        rmax = float(np.max(halo_radius_arcsec(gb[k], cfg)))
        # coord.search_around_sky(other) returns (idx into other, idx into coord, ...)
        ib, is_, sp, _ = cs.search_around_sky(cb, rmax * u.arcsec)
        sp = sp.to(u.arcsec).value
        inside = sp <= halo_radius_arcsec(gb[k][ib], cfg)
        pieces.append((k[ib[inside]], is_[inside], sp[inside]))
    i_b = np.concatenate([p[0] for p in pieces]).astype(int)
    i_s = np.concatenate([p[1] for p in pieces]).astype(int)
    sep = np.concatenate([p[2] for p in pieces])
    own = out["gaia_source_id"].to_numpy()
    bid = b["gaia_source_id"].astype("int64").to_numpy()
    not_own = np.array([pd.isna(own[s]) or int(own[s]) != bid[k] for k, s in zip(i_b, i_s)], bool)
    i_b, i_s, sep = i_b[not_own], i_s[not_own], sep[not_own]
    g = b["gaia_g"].to_numpy(float)[i_b]
    r = sep / halo_radius_arcsec(g, cfg)
    order = np.argsort(r)[::-1]  # write worst (smallest ratio) last
    ratio[i_s[order]] = r[order]
    g_out[i_s[order]] = g[order]
    sep_out[i_s[order]] = sep[order]
    pmra_out[i_s[order]] = b["gaia_pmra_mas_yr"].to_numpy(float)[i_b][order]
    pmdec_out[i_s[order]] = b["gaia_pmdec_mas_yr"].to_numpy(float)[i_b][order]
    return g_out, sep_out, ratio, pmra_out, pmdec_out


def main() -> None:
    ap = C.field_arg_parser(__doc__.splitlines()[0])
    ap.add_argument("--red", action="store_true", help="v5: catwise_red.parquet -> xmatch_red.parquet")
    args = ap.parse_args()
    cfg = C.load_pipeline_config()
    field = C.get_field(args.field)
    C.guard_test_field(field)
    d = C.derived_dir(field["name"])
    stem = "_red" if args.red else ""
    cw = pd.read_parquet(d / f"catwise{stem}.parquet")
    gaia = fetch_gaia(cfg, field)  # same cached Gaia tiles as the main run
    out = crossmatch(cw, gaia, cfg)
    out.to_parquet(d / f"xmatch{stem}.parquet", index=False)
    print(f"wrote {d / f'xmatch{stem}.parquet'}: {int(out['gaia_match'].sum())}/{len(out)} with a Gaia match "
          f"({int(out['gaia_pm_mismatch'].sum())} motion mismatches)")


if __name__ == "__main__":
    main()
