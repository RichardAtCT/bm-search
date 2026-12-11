"""Step 2: query CatWISE2020 in a field with a loose pre-filter, cached per tile.

Output: data/derived/<field>/catwise.parquet (all pre-filtered sources in the field).
Raw tile results and their query text live in data/raw/catwise/.

Column names follow the CatWISE2020 SIS / IRSA column description page
(https://irsa.ipac.caltech.edu/data/WISE/CatWISE/gator_docs/catwise_colDescriptions.html).
Before the first real query, check_columns() reads TAP_SCHEMA so a wrong name fails loudly.
Motions (pmra, pmdec, sigpmra, sigpmdec) are arcsec/yr; pmra is mu_alpha*cos(dec).
"""
from __future__ import annotations

import sys

import pandas as pd

import common as C

COLUMNS = [
    "source_name", "source_id", "ra", "dec", "sigra", "sigdec",
    "ra_pm", "dec_pm",
    "w1mpro", "w1sigmpro", "w1snr", "w2mpro", "w2sigmpro", "w2snr",
    "pmra", "pmdec", "sigpmra", "sigpmdec",
    "meanobsmjd", "par_pm", "par_stat",
    "ab_flags", "cc_flags", "nb", "na", "ka", "km",
]

# rename to unit-carrying names once data is local
RENAME = {
    "pmra": "pmra_arcsec_yr", "pmdec": "pmdec_arcsec_yr",
    "sigpmra": "sig_pmra_arcsec_yr", "sigpmdec": "sig_pmdec_arcsec_yr",
    "sigra": "sigra_arcsec", "sigdec": "sigdec_arcsec",
    "par_pm": "par_pm_arcsec", "par_stat": "par_stat_arcsec",
    "ra": "ra_stat_deg", "dec": "dec_stat_deg",
    "ra_pm": "ra_deg", "dec_pm": "dec_deg",   # motion-fit position at MJD 57170
}


def check_columns(cfg: dict) -> None:
    table = cfg["archives"]["catwise_table"]
    q = f"SELECT column_name, unit, datatype FROM TAP_SCHEMA.columns WHERE table_name = '{table}'"
    schema = C.cached_query("schema", q, lambda: C.tap_query(cfg["archives"]["irsa_tap"], q),
                            name="catwise_2020_columns")
    have = set(schema["column_name"].str.lower())
    missing = [c for c in COLUMNS if c not in have]
    if missing:
        sys.exit(f"CatWISE columns not in TAP_SCHEMA: {missing}. Fix COLUMNS in query_catwise.py.")


def build_query(cfg: dict, field: dict, tile: dict) -> str:
    q = cfg["query"]
    snr = q["prefilter_pm_snr"]
    # total-motion S/N >= k  <=>  mu^2 >= k * sqrt(pmra^2 sig_ra^2 + pmdec^2 sig_dec^2)
    pm_cond = (f"(pmra*pmra + pmdec*pmdec) >= {snr} * "
               f"SQRT(pmra*pmra*sigpmra*sigpmra + pmdec*pmdec*sigpmdec*sigpmdec)")
    col_cond = f"(w1mpro - w2mpro) >= {q['prefilter_w1w2']}"
    if q.get("keep_w1_dropouts", True):
        col_cond = f"({col_cond} OR w1mpro IS NULL)"
    return (
        f"SELECT {', '.join(COLUMNS)} FROM {cfg['archives']['catwise_table']} "
        f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {field['ra_deg']}, "
        f"{field['dec_deg']}, {field['radius_deg']})) = 1 "
        f"AND {C.ra_box_condition('ra', 'dec', tile)} "
        f"AND {pm_cond} AND {col_cond}"
    )


def build_query_red(cfg: dict, field: dict, tile: dict) -> str:
    """v5: red sources to a fainter W2 limit with NO motion pre-filter (config query.red).

    CatWISE motions of faint T dwarfs are often below S/N 3, so the main pre-filter loses
    them before unTimely can re-measure them. This query keeps every red source; their
    motions come from untimely_pm.py --red.
    """
    r = cfg["query"]["red"]
    return (
        f"SELECT {', '.join(COLUMNS)} FROM {cfg['archives']['catwise_table']} "
        f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {field['ra_deg']}, "
        f"{field['dec_deg']}, {field['radius_deg']})) = 1 "
        f"AND {C.ra_box_condition('ra', 'dec', tile)} "
        f"AND w2mpro <= {r['w2_max']} AND ((w1mpro - w2mpro) >= {r['w1w2_min']} OR w1mpro IS NULL)"
    )


def tidy(df: pd.DataFrame) -> pd.DataFrame:
    df = df.rename(columns=RENAME)
    for c in ("ab_flags", "cc_flags", "source_name", "source_id"):
        if c in df:
            df[c] = df[c].astype(str).str.strip()
    return df


def main() -> None:
    ap = C.field_arg_parser(__doc__.splitlines()[0])
    ap.add_argument("--red", action="store_true", help="v5 red query without motion pre-filter")
    args = ap.parse_args()
    cfg = C.load_pipeline_config()
    field = C.get_field(args.field)
    C.guard_test_field(field)
    qf = C.query_field(field)
    tiles = C.field_tiles(qf, cfg["query"]["tile_deg"])
    print(f"{field['name']}: {len(tiles)} tiles")
    if not (C.raw_dir("schema") / "catwise_2020_columns.parquet").exists() and \
            not all((C.raw_dir("catwise") / f"{field['name']}_{i:03d}.parquet").exists()
                    for i in range(len(tiles))):
        check_columns(cfg)
    parts = []
    for i, t in enumerate(tiles):
        q = build_query_red(cfg, qf, t) if args.red else build_query(cfg, qf, t)
        df = C.cached_query("catwise_red" if args.red else "catwise", q,
                            lambda q=q: C.tap_query(cfg["archives"]["irsa_tap"], q),
                            name=f"{field['name']}_{i:03d}")
        parts.append(df)
        print(f"  tile {i + 1}/{len(tiles)}: {len(df)} rows", flush=True)
    df = tidy(pd.concat(parts, ignore_index=True))
    df = df.drop_duplicates("source_id")
    # field membership on the motion-fit position (MJD 57170), as for the reference lists
    df = df[C.in_field(df["ra_deg"], df["dec_deg"], field)]
    df["w1w2"] = df["w1mpro"] - df["w2mpro"]
    out = C.derived_dir(field["name"]) / "catwise.parquet"
    if args.red:  # only rows the main pre-filter did not already keep
        main_ids = set(pd.read_parquet(out, columns=["source_id"])["source_id"])
        df = df[~df["source_id"].isin(main_ids)]
        out = out.with_name("catwise_red.parquet")
    df.to_parquet(out, index=False)
    print(f"wrote {out} ({len(df)} sources)")


if __name__ == "__main__":
    main()
