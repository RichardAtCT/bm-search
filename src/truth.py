"""Step 6: load reference lists, score survivors, explain every miss.

Reference lists (normalised to one schema, motions in arcsec/yr):
  * UltracoolSheet v2.1.0 (Best et al. 2025), Zenodo record 15802304, "Main" sheet.
  * Backyard Worlds L/T candidates (Schneider et al. 2026, AJ 171, 341), journal MRT,
    placed by hand at archives.byw_table_path. Positions come from the CatWISE
    designation (epoch MJD 57170); motions are mas/yr in the table.

Outputs:
  data/derived/<field>/known.parquet       known L/T/Y dwarfs in the field + status
  out/<field>/candidates.csv               every survivor, labelled known/unknown
  out/<field>/misses.csv                   every known object missed, with reason
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import common as C

REF_SCHEMA = ["ref_name", "ref_list", "ra_deg", "dec_deg", "epoch_jyear",
              "pmra_arcsec_yr", "pmdec_arcsec_yr", "spt", "spt_class", "ref_w2_mag"]

# ------------------------------------------------------------------ loading


def spt_class(spt) -> str:
    """'L', 'T' or 'Y' from a spectral type string ('L3.5', 'sdT2', 'T7 pec'); else ''."""
    if not isinstance(spt, str):
        return ""
    m = re.search(r"([MLTY])\s*\d", spt.strip())
    return m.group(1) if m and m.group(1) in "LTY" else ""


def fetch_ultracoolsheet(cfg: dict) -> Path:
    d = C.raw_dir("refs")
    path = d / "ultracoolsheet_v2.1.0_main.csv"
    meta = d / "ultracoolsheet_v2.1.0_main.json"
    if path.exists():
        return path
    import datetime as dt
    import requests

    url = cfg["archives"]["ultracoolsheet_url"]
    r = requests.get(url, timeout=300)
    r.raise_for_status()
    path.write_bytes(r.content)
    meta.write_text(json.dumps({"query": url, "timestamp_utc":
                                dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")}, indent=2))
    return path


def load_ultracoolsheet(cfg: dict) -> pd.DataFrame:
    raw = pd.read_csv(fetch_ultracoolsheet(cfg), low_memory=False)
    need = ["name", "ra_j2000_formula", "dec_j2000_formula", "spt_opt", "spt_ir",
            "pmra_formula", "pmdec_formula", "W2"]
    missing = [c for c in need if c not in raw.columns]
    if missing:
        sys.exit(f"UltracoolSheet columns missing: {missing}. Have: {list(raw.columns)[:40]}...")
    opt = raw["spt_opt"].map(spt_class)
    ir = raw["spt_ir"].map(spt_class)
    # prefer the near-IR class (standard for T/Y), fall back to optical
    cls = np.where(ir != "", ir, opt)
    spt = np.where(raw["spt_ir"].notna(), raw["spt_ir"], raw["spt_opt"])
    df = pd.DataFrame({
        "ref_name": raw["name"].astype(str),
        "ref_list": "UltracoolSheet",
        "ra_deg": pd.to_numeric(raw["ra_j2000_formula"], errors="coerce"),
        "dec_deg": pd.to_numeric(raw["dec_j2000_formula"], errors="coerce"),
        "epoch_jyear": cfg["epochs"]["ultracoolsheet_jyear"],
        # UltracoolSheet motions are mas/yr
        "pmra_arcsec_yr": C.mas_to_arcsec(pd.to_numeric(raw["pmra_formula"], errors="coerce")),
        "pmdec_arcsec_yr": C.mas_to_arcsec(pd.to_numeric(raw["pmdec_formula"], errors="coerce")),
        "spt": spt,
        "spt_class": cls,
        "ref_w2_mag": pd.to_numeric(raw["W2"], errors="coerce"),
    })
    return df[df["spt_class"].isin(["L", "T", "Y"])].reset_index(drop=True)


DESIG = re.compile(r"J(\d{2})(\d{2})(\d{2}(?:\.\d+)?)([+-])(\d{2})(\d{2})(\d{2}(?:\.\d+)?)")


def designation_to_radec(name: str) -> tuple[float, float]:
    """'CWISE J123456.78+123456.7' -> (ra_deg, dec_deg). Truncated, so good to ~0.1-0.2"."""
    m = DESIG.search(str(name).replace(" ", ""))
    if not m:
        return np.nan, np.nan
    h, mi, s, sign, d, dm, ds = m.groups()
    ra = 15 * (int(h) + int(mi) / 60 + float(s) / 3600)
    dec = int(d) + int(dm) / 60 + float(ds) / 3600
    return ra, (-dec if sign == "-" else dec)


def load_byw(cfg: dict) -> pd.DataFrame | None:
    rel = Path(cfg["archives"]["byw_table_path"])
    tries = [C.REPO / rel, C.data_dir() / rel.relative_to("data")]
    tries += [t.with_suffix(".csv") for t in tries]
    path = next((t for t in tries if t.exists()), tries[0])
    if not path.exists():
        print(f"WARNING: Backyard Worlds table not found at {path}; scoring against UltracoolSheet only")
        return None
    units = {}
    if path.suffix == ".csv":
        raw = pd.read_csv(path)
    else:
        from astropy.io import ascii
        tab = ascii.read(path, format="cds")
        units = {c.lower().replace("-", "_"): str(tab[c].unit) for c in tab.colnames}
        raw = tab.to_pandas()
    cols = {c.lower().replace("-", "_"): c for c in raw.columns}
    need = ["name_cwise", "pmra", "pmde", "w2mag"]
    missing = [c for c in need if c not in cols] + ([] if ("phot_type" in cols or "spt" in cols) else ["phot_type|spt"])
    if missing:
        sys.exit(f"Backyard Worlds table {path} lacks columns {missing}; have {list(raw.columns)}. "
                 "Update load_byw() to the published names.")
    for c in ("pmra", "pmde"):
        if c in units and units[c] not in ("mas / yr", "mas/yr", "mas yr-1"):
            sys.exit(f"Backyard Worlds column {c} has unit {units[c]!r}, expected mas/yr")

    def col(name):
        return raw[cols[name]] if name in cols else pd.Series(np.nan, index=raw.index)

    radec = np.array([designation_to_radec(n) for n in col("name_cwise")])
    cls_src = col("phot_type") if "phot_type" in cols else col("spt")
    df = pd.DataFrame({
        "ref_name": col("name_cwise").astype(str),
        "ref_list": "BackyardWorlds2026",
        "ra_deg": radec[:, 0], "dec_deg": radec[:, 1],
        "epoch_jyear": float(C.mjd_to_jyear(cfg["epochs"]["catwise_mjd"])),
        # table motions are mas/yr
        "pmra_arcsec_yr": C.mas_to_arcsec(pd.to_numeric(col("pmra"), errors="coerce")),
        "pmdec_arcsec_yr": C.mas_to_arcsec(pd.to_numeric(col("pmde"), errors="coerce")),
        "spt": cls_src.astype(str),
        "spt_class": cls_src.astype(str).map(lambda s: spt_class(s) or (s.strip()[:1] if s.strip()[:1] in "LTY" else "")),
        "ref_w2_mag": pd.to_numeric(col("w2mag"), errors="coerce"),
    })
    bad = ~np.isfinite(df["ra_deg"])
    if bad.any():
        print(f"WARNING: {int(bad.sum())} Backyard Worlds rows have unparseable designations; dropped")
    out = df[df["spt_class"].isin(["L", "T", "Y"]) & ~bad].reset_index(drop=True)
    print(f"Backyard Worlds: {len(out)} L/T/Y rows of {len(raw)}")
    return out


def at_epoch(df: pd.DataFrame, jyear: float):
    return C.propagate(df["ra_deg"], df["dec_deg"], df["pmra_arcsec_yr"], df["pmdec_arcsec_yr"],
                       jyear - df["epoch_jyear"].to_numpy(float))


def merge_refs(ucs: pd.DataFrame, byw: pd.DataFrame | None, jyear: float, radius_arcsec: float) -> pd.DataFrame:
    ucs = ucs.copy()
    ucs["in_ucs"], ucs["in_byw"] = True, False
    if byw is None or not len(byw):
        return ucs
    byw = byw.copy()
    ra_u, de_u = at_epoch(ucs, jyear)
    ra_b, de_b = at_epoch(byw, jyear)
    idx, _ = C.nearest_match(ra_b, de_b, ra_u, de_u, radius_arcsec)
    ucs.loc[ucs.index[idx[idx >= 0]], "in_byw"] = True
    new = byw[idx < 0].copy()
    new["in_ucs"], new["in_byw"] = False, True
    return pd.concat([ucs, new], ignore_index=True)


def refs_in_field(refs: pd.DataFrame, field: dict, jyear: float) -> pd.DataFrame:
    ra, dec = at_epoch(refs, jyear)
    keep = C.in_field(ra, dec, field)
    out = refs[keep].copy()
    out["ra_cw_epoch_deg"], out["dec_cw_epoch_deg"] = ra[keep], dec[keep]
    return out.reset_index(drop=True)


def load_refs(cfg: dict) -> pd.DataFrame:
    jyear = float(C.mjd_to_jyear(cfg["epochs"]["catwise_mjd"]))
    return merge_refs(load_ultracoolsheet(cfg), load_byw(cfg), jyear, cfg["crossmatch"]["ref_radius_arcsec"])


# ------------------------------------------------------------------ matching


def match_refs_to_catwise(known: pd.DataFrame, cw: pd.DataFrame, cfg: dict) -> np.ndarray:
    """Index into cw for each known object, or -1 (the best single match)."""
    return match_refs_to_catwise_all(known, cw, cfg)[0]


def match_refs_to_catwise_all(known: pd.DataFrame, cw: pd.DataFrame, cfg: dict):
    """(best index into cw or -1, list of all matching cw indices) for each known object.

    CatWISE often splits a fast mover into several rows (nb>1), so every row that
    matches a known object is kept: the object is recovered if any of them survives,
    and none of them is counted as an unknown candidate.

    Pass 1: ref positions moved to the CatWISE epoch, radius = base + 1 yr of motion.
    Pass 2 (unmatched only): radius widened to cover the whole epoch gap (in case a
    list's position epoch is not what we assume), accepted only if the CatWISE
    motion agrees with the reference motion.
    """
    base = cfg["crossmatch"]["ref_radius_arcsec"]
    jyear = float(C.mjd_to_jyear(cfg["epochs"]["catwise_mjd"]))
    mu = C.total_pm(known["pmra_arcsec_yr"], known["pmdec_arcsec_yr"])
    mu = np.nan_to_num(mu)
    idx = np.full(len(known), -1)
    allm: list[list[int]] = [[] for _ in range(len(known))]
    if not len(known) or not len(cw):
        return idx, allm
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    c_ref = SkyCoord(known["ra_cw_epoch_deg"].to_numpy() * u.deg, known["dec_cw_epoch_deg"].to_numpy() * u.deg)
    c_cw = SkyCoord(cw["ra_deg"].to_numpy() * u.deg, cw["dec_deg"].to_numpy() * u.deg)
    gap = np.abs(jyear - known["epoch_jyear"].to_numpy(float))
    r1 = base + mu * 1.0
    r2 = base + mu * (gap + 1.0)
    rmax = float(np.nanmax(r2)) if len(r2) else base
    # coord.search_around_sky(other) returns (idx into other, idx into coord, sep, dist)
    i_cw, i_ref, sep, _ = c_ref.search_around_sky(c_cw, rmax * u.arcsec)
    sep = sep.to(u.arcsec).value
    pairs = pd.DataFrame({"k": i_ref, "c": i_cw, "sep": sep})
    cw_pmra = cw["pmra_arcsec_yr"].to_numpy(float)
    cw_pmdec = cw["pmdec_arcsec_yr"].to_numpy(float)
    for k, grp in pairs.groupby("k"):
        g1 = grp[grp["sep"] <= r1[k]]
        if len(g1):
            idx[k] = int(g1.loc[g1["sep"].idxmin(), "c"])
            allm[k] = [int(c) for c in g1.sort_values("sep")["c"]]
            continue
        g2 = grp[grp["sep"] <= r2[k]]
        if len(g2) and mu[k] > 0:
            dpm = np.hypot(cw_pmra[g2["c"]] - known["pmra_arcsec_yr"].iat[k],
                           cw_pmdec[g2["c"]] - known["pmdec_arcsec_yr"].iat[k])
            ok = dpm < max(0.1, 0.3 * mu[k])
            if ok.any():
                cs, ss = g2["c"].to_numpy()[ok], g2["sep"].to_numpy()[ok]
                idx[k] = int(cs[np.argmin(ss)])
                allm[k] = [int(c) for c in cs[np.argsort(ss)]]

    # Pass 3: references with no motion of their own. Move nearby CatWISE sources back
    # to the reference epoch with the CatWISE motion and match at the base radius.
    no_pm = np.where((idx < 0) & (mu == 0))[0]
    if len(no_pm):
        c_np = c_ref[no_pm]
        wide = base + 3.0 * float(np.nanmax(gap[no_pm]) if len(no_pm) else 0)  # up to 3"/yr movers
        j_cw, j_k, _, _ = c_np.search_around_sky(c_cw, min(wide, 120.0) * u.arcsec)
        for kk in np.unique(j_k):
            k = no_pm[kk]
            cands = j_cw[j_k == kk]
            ra_b, de_b = C.propagate(cw["ra_deg"].to_numpy()[cands], cw["dec_deg"].to_numpy()[cands],
                                     cw_pmra[cands], cw_pmdec[cands], known["epoch_jyear"].iat[k] - jyear)
            s = C.angsep_deg(ra_b, de_b, known["ra_deg"].iat[k], known["dec_deg"].iat[k]) * 3600
            ok = np.isfinite(s) & (s <= base)
            if ok.any():
                idx[k] = int(cands[np.nanargmin(s)])
                allm[k] = [int(c) for c in cands[ok][np.argsort(s[ok])]]
    return idx, allm


# ------------------------------------------------------------------ misses

PREFILTER_REASON = "not in pre-filtered CatWISE download (fails pm S/N>=3 or W1-W2>=0.2 pre-filter, or no CatWISE detection)"

REASON_TEXT = {
    "flags": "artefact/contamination flag set (ab_flags or cc_flags)",
    "blend": "blended fit (nb>1 or na>0)",
    "w2_limit": "W2 outside the limits (fainter than the cut, or saturated)",
    "w2_snr": "W2 S/N below threshold",
    "pm_min": "CatWISE motion below the cut",
    "pm_snr": "CatWISE motion S/N below the cut",
    "colour": "W1-W2 bluer than the cut",
    "gaia_star": "Gaia match looks like an ordinary star",
    "bright_nb": "inside the halo of a bright Gaia star",
    "chain": "one of a chain of nearby movers (solar-system trail or streak)",
}


def score(field: dict, cfg: dict, refs: pd.DataFrame, cuts_df: pd.DataFrame):
    jyear = float(C.mjd_to_jyear(cfg["epochs"]["catwise_mjd"]))
    known = refs_in_field(refs, field, jyear)
    idx, allm = match_refs_to_catwise_all(known, cuts_df, cfg)
    surv_flag = cuts_df["survivor"].to_numpy(bool)
    # CatWISE may split one object into several rows: if any matching row survives,
    # the object is recovered and that row is reported
    for k, cs in enumerate(allm):
        s_cs = [c for c in cs if surv_flag[c]]
        if s_cs:
            idx[k] = s_cs[0]
    known["n_catwise_rows"] = [len(cs) for cs in allm]
    # every matched CatWISE row belongs to a known object (built before collapsing)
    sid = cuts_df["source_id"].to_numpy()
    name_map, spt_map = {}, {}
    for k, cs in enumerate(allm):
        for c in cs:
            name_map.setdefault(sid[c], known["ref_name"].iat[k])
            spt_map.setdefault(sid[c], known["spt"].iat[k])
    # one CatWISE source = one known object: collapse duplicate reference rows
    # (same object in both lists not caught by merge_refs, binary components)
    known["also_matched"] = ""
    keep = np.ones(len(known), bool)
    for j in np.unique(idx[idx >= 0]):
        rows = np.where(idx == j)[0]
        if len(rows) > 1:
            known.loc[known.index[rows[0]], "also_matched"] = "; ".join(known["ref_name"].iloc[rows[1:]])
            keep[rows[1:]] = False
    if (~keep).any():
        print(f"collapsed {int((~keep).sum())} duplicate reference rows sharing a CatWISE counterpart")
    allm = [cs for cs, kp in zip(allm, keep) if kp]
    known, idx = known[keep].reset_index(drop=True), idx[keep]
    known["catwise_source_id"] = pd.Series(np.where(idx >= 0, cuts_df["source_id"].to_numpy()[np.maximum(idx, 0)], None), dtype=object)
    cw_cols = ["pm_arcsec_yr", "w2mpro", "w1w2", "survivor", "first_failed_cut", "failed_cuts"]
    for c in cw_cols:
        vals = cuts_df[c].to_numpy()[np.maximum(idx, 0)].astype(object)
        vals[idx < 0] = None
        known[f"cw_{c}"] = vals

    lim = cfg["cuts"]
    ref_pm = C.total_pm(known["pmra_arcsec_yr"], known["pmdec_arcsec_yr"])
    pm_for_limit = np.where(np.isfinite(ref_pm), ref_pm, pd.to_numeric(known["cw_pm_arcsec_yr"], errors="coerce"))
    w2_for_limit = np.where(np.isfinite(known["ref_w2_mag"]), known["ref_w2_mag"],
                            pd.to_numeric(known["cw_w2mpro"], errors="coerce"))
    known["limit_pm_arcsec_yr"], known["limit_w2_mag"] = pm_for_limit, w2_for_limit
    known["inside_limits"] = (w2_for_limit <= lim["w2_max"]) & (w2_for_limit >= lim.get("w2_min", -np.inf)) \
        & (pm_for_limit >= lim["pm_min_arcsec_yr"])
    known["recovered"] = known["cw_survivor"].fillna(False).astype(bool)

    reasons = []
    for _, r in known.iterrows():
        if r["recovered"]:
            reasons.append("")
        elif pd.isna(r["catwise_source_id"]):
            reasons.append(PREFILTER_REASON)
        else:
            reasons.append(REASON_TEXT.get(r["cw_first_failed_cut"], r["cw_first_failed_cut"]))
    known["miss_reason"] = reasons

    # label survivors
    surv = cuts_df[cuts_df["survivor"]].copy()
    surv["label"] = np.where(surv["source_id"].isin(name_map), "known", "unknown")
    surv["ref_name"] = surv["source_id"].map(name_map)
    surv["ref_spt"] = surv["source_id"].map(spt_map)
    surv = surv.sort_values(["h_w2", "w1w2"], ascending=[False, False]).reset_index(drop=True)
    surv["rank"] = np.arange(1, len(surv) + 1)
    return known, surv


def refine_prefilter_misses(known: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    """For known objects absent from the pre-filtered download, look them up in CatWISE
    without the pre-filter (small cached cone) to say which part of the pre-filter they fail."""
    import os
    todo = known.index[known["miss_reason"] == PREFILTER_REASON]
    if os.environ.get("BM_OFFLINE") == "1" or not len(todo):
        return known
    import query_catwise as Q
    for i in todo:
        r = known.loc[i]
        mu = np.nan_to_num(np.hypot(r["pmra_arcsec_yr"], r["pmdec_arcsec_yr"]))
        rad = (cfg["crossmatch"]["ref_radius_arcsec"] + mu * 2) / 3600
        q = (f"SELECT {', '.join(Q.COLUMNS)} FROM {cfg['archives']['catwise_table']} WHERE "
             f"CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {r['ra_cw_epoch_deg']:.6f}, "
             f"{r['dec_cw_epoch_deg']:.6f}, {rad:.6f})) = 1")
        try:
            df = C.cached_query("catwise_cone", q, lambda q=q: C.tap_query(cfg["archives"]["irsa_tap"], q))
        except Exception as e:  # network trouble: keep the generic reason
            print(f"  cone lookup failed for {r['ref_name']}: {e}")
            continue
        if not len(df):
            known.at[i, "miss_reason"] = "no CatWISE2020 detection within the search radius"
            continue
        df = Q.tidy(df)
        sep = C.angsep_deg(df["ra_deg"], df["dec_deg"], r["ra_cw_epoch_deg"], r["dec_cw_epoch_deg"])
        s = df.iloc[int(np.argmin(sep))]
        if not (np.isfinite(s["pmra_arcsec_yr"]) and np.isfinite(s["pmdec_arcsec_yr"])):
            known.at[i, "miss_reason"] = "no usable CatWISE motion"
            continue
        mu_cw = np.hypot(s["pmra_arcsec_yr"], s["pmdec_arcsec_yr"])
        sig = C.total_pm_error(s["pmra_arcsec_yr"], s["pmdec_arcsec_yr"], s["sig_pmra_arcsec_yr"], s["sig_pmdec_arcsec_yr"])
        why = []
        if mu_cw / sig < cfg["query"]["prefilter_pm_snr"]:
            why.append(f"CatWISE motion S/N {mu_cw / sig:.1f} < pre-filter {cfg['query']['prefilter_pm_snr']}")
        w1w2 = s["w1mpro"] - s["w2mpro"]
        if np.isfinite(w1w2) and w1w2 < cfg["query"]["prefilter_w1w2"]:
            why.append(f"W1-W2 {w1w2:.2f} < pre-filter {cfg['query']['prefilter_w1w2']}")
        known.at[i, "miss_reason"] = "; ".join(why) or "in CatWISE but not in pre-filtered download (check)"
    return known


def main() -> None:
    args = C.field_arg_parser(__doc__.splitlines()[0]).parse_args()
    cfg = C.load_pipeline_config()
    field = C.get_field(args.field)
    C.guard_test_field(field)
    d = C.derived_dir(field["name"])
    cuts_df = pd.read_parquet(d / "cuts.parquet")
    refs = load_refs(cfg)
    known, surv = score(field, cfg, refs, cuts_df)
    known = refine_prefilter_misses(known, cfg)
    known.to_parquet(d / "known.parquet", index=False)
    surv.to_parquet(d / "survivors_labelled.parquet", index=False)
    o = C.out_dir(field["name"])
    cand_cols = ["rank", "label", "ref_name", "ref_spt", "source_name", "source_id", "ra_deg", "dec_deg",
                 "w1mpro", "w2mpro", "w1w2", "pm_arcsec_yr", "sig_pm_arcsec_yr", "pm_snr", "h_w2",
                 "gaia_match", "gaia_source_id", "gaia_sep_arcsec", "gaia_g", "gaia_plx_mas", "gaia_pm_mismatch"]
    C.write_csv(surv[[c for c in cand_cols if c in surv]], o / "candidates.csv")
    miss = known[~known["recovered"]]
    miss_cols = ["ref_name", "ref_list", "spt", "ra_cw_epoch_deg", "dec_cw_epoch_deg", "limit_w2_mag",
                 "limit_pm_arcsec_yr", "inside_limits", "catwise_source_id", "cw_w2mpro", "cw_pm_arcsec_yr",
                 "cw_w1w2", "cw_failed_cuts", "miss_reason"]
    C.write_csv(miss[miss_cols].sort_values("inside_limits", ascending=False), o / "misses.csv")
    inl = known["inside_limits"]
    print(f"known L/T/Y in field: {len(known)}; inside limits: {int(inl.sum())}; "
          f"recovered inside limits: {int((known['recovered'] & inl).sum())}; "
          f"survivors: {len(surv)} ({int((surv['label'] == 'unknown').sum())} unknown)")


if __name__ == "__main__":
    main()
