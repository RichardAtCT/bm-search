"""Step 3: cross-match pre-filtered CatWISE sources to Gaia DR3 at a shared epoch.

CatWISE motion-fit positions (ra_pm, dec_pm) are at MJD 57170 (J2015.40); Gaia DR3
positions are at J2016.0. CatWISE positions are moved forward by their own
motions (arcsec/yr) to J2016.0 before matching. Gaia motions are mas/yr and are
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


def build_query(cfg: dict, field: dict, tile: dict) -> str:
    r = field["radius_deg"]  # callers pass C.query_field(field), already padded
    return (
        f"SELECT {', '.join(GAIA_COLUMNS)} FROM {cfg['archives']['gaia_table']} "
        f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {field['ra_deg']}, "
        f"{field['dec_deg']}, {r})) = 1 AND {C.ra_box_condition('ra', 'dec', tile)}"
    )


def fetch_gaia(cfg: dict, field: dict) -> pd.DataFrame:
    qf = C.query_field(field)
    tiles = C.field_tiles(qf, cfg["query"]["tile_deg"])
    parts = []
    for i, t in enumerate(tiles):
        q = build_query(cfg, qf, t)
        parts.append(C.cached_query("gaia", q, lambda q=q: C.tap_query(cfg["archives"]["gaia_tap"], q, sync_ok=False),
                                    name=f"{field['name']}_{i:03d}"))
        print(f"  gaia tile {i + 1}/{len(tiles)}: {len(parts[-1])} rows", flush=True)
    g = pd.concat(parts, ignore_index=True).drop_duplicates("source_id")
    return g.rename(columns=GAIA_RENAME)


def crossmatch(cw: pd.DataFrame, gaia: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    ep = cfg["epochs"]
    xm = cfg["crossmatch"]
    dt_yr = ep["gaia_jyear"] - C.mjd_to_jyear(ep["catwise_mjd"])
    ra16, dec16 = C.propagate(cw["ra_deg"], cw["dec_deg"],
                              cw["pmra_arcsec_yr"], cw["pmdec_arcsec_yr"], dt_yr)
    out = cw.copy()
    out["ra_j2016_deg"], out["dec_j2016_deg"] = ra16, dec16
    if len(gaia) and not np.allclose(gaia["gaia_ref_epoch_jyear"].dropna(), ep["gaia_jyear"]):
        raise ValueError("Gaia ref_epoch differs from config epochs.gaia_jyear")
    idx, sep = C.nearest_match(ra16, dec16, gaia["gaia_ra_deg"], gaia["gaia_dec_deg"],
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
    return out


def main() -> None:
    args = C.field_arg_parser(__doc__.splitlines()[0]).parse_args()
    cfg = C.load_pipeline_config()
    field = C.get_field(args.field)
    C.guard_test_field(field)
    d = C.derived_dir(field["name"])
    cw = pd.read_parquet(d / "catwise.parquet")
    gaia = fetch_gaia(cfg, field)
    out = crossmatch(cw, gaia, cfg)
    out.to_parquet(d / "xmatch.parquet", index=False)
    print(f"wrote {d / 'xmatch.parquet'}: {int(out['gaia_match'].sum())}/{len(out)} with a Gaia match "
          f"({int(out['gaia_pm_mismatch'].sum())} motion mismatches)")


if __name__ == "__main__":
    main()
