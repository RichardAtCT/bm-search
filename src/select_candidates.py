"""Step 4-5: apply candidate cuts and rank survivors by reduced proper motion.

(SPEC calls this select.py; it is named select_candidates.py because a module
called `select` in src/ would shadow Python's standard-library `select`, which
subprocess needs.)

Every source gets a boolean column per cut (cut_*) and `first_failed_cut`, so
misses can be explained later. Output:
  data/derived/<field>/cuts.parquet   all pre-filtered sources + cut columns
  data/derived/<field>/survivors.parquet
"""
from __future__ import annotations

import numpy as np
import pandas as pd

import common as C

# order matters: first_failed_cut reports the first in this list
CUT_ORDER = ["flags", "blend", "w2_limit", "w2_snr", "pm_min", "pm_snr", "colour", "gaia_star", "bright_nb", "chain"]


def add_derived(df: pd.DataFrame, cuts: dict) -> pd.DataFrame:
    df = df.copy()
    floor = cuts["pm_sys_floor_arcsec_yr"]
    s_ra = np.hypot(df["sig_pmra_arcsec_yr"], floor)
    s_dec = np.hypot(df["sig_pmdec_arcsec_yr"], floor)
    df["pm_arcsec_yr"] = C.total_pm(df["pmra_arcsec_yr"], df["pmdec_arcsec_yr"])
    df["sig_pm_arcsec_yr"] = C.total_pm_error(df["pmra_arcsec_yr"], df["pmdec_arcsec_yr"], s_ra, s_dec)
    df["pm_snr"] = df["pm_arcsec_yr"] / df["sig_pm_arcsec_yr"]
    df["w1w2"] = df["w1mpro"] - df["w2mpro"]
    df["h_w2"] = C.reduced_pm_w2(df["w2mpro"], df["pm_arcsec_yr"])
    if "gaia_plx_mas" in df:
        df["gaia_abs_g"] = C.abs_mag_from_parallax(df["gaia_g"].astype(float), df["gaia_plx_mas"].astype(float))
        df["gaia_g_rp"] = df["gaia_g"].astype(float) - df["gaia_rp"].astype(float)
        df["gaia_plx_snr"] = df["gaia_plx_mas"].astype(float) / df["gaia_plx_err_mas"].astype(float)
    return df


def gaia_star_mask(df: pd.DataFrame, cuts: dict) -> np.ndarray:
    """True where a Gaia match says 'clearly an ordinary star'.

    Only used when the match is trustworthy: Gaia has a 5-parameter motion and it
    agrees with CatWISE. A 2-parameter Gaia source (no motion) within the radius may
    be an unrelated neighbour, so it never rejects. Bright UCDs in Gaia have red
    G-RP and faint M_G, so they are kept.
    """
    if "gaia_match" not in df:
        return np.zeros(len(df), bool)
    has_pm = np.isfinite(df["gaia_pmra_mas_yr"].astype(float)) & np.isfinite(df["gaia_pmdec_mas_yr"].astype(float)) \
        if "gaia_pmra_mas_yr" in df else pd.Series(False, index=df.index)
    good = df["gaia_match"].astype(bool) & ~df["gaia_pm_mismatch"].astype(bool) & has_pm
    # v4 (Gaia DR4): a match whose DR4 astrometry is flagged unreliable never rejects
    if cuts.get("gaia_skip_unreliable") and "gaia_unreliable_astrometry" in df:
        good &= ~df["gaia_unreliable_astrometry"].astype(bool)
    abs_g = df["gaia_abs_g"].to_numpy(float)
    plx_snr = df["gaia_plx_snr"].to_numpy(float)
    g_rp = df["gaia_g_rp"].to_numpy(float)
    bright = (plx_snr >= cuts["gaia_plx_snr_min"]) & (abs_g < cuts["gaia_abs_g_star_max"])
    blue = np.isfinite(g_rp) & (g_rp < cuts["gaia_g_rp_star_max"])
    # A Gaia source within gaia_close_sep_arcsec with a strong parallax and star-like M_G
    # is the same object even when its motion disagrees with CatWISE's (CatWISE motions
    # of bright, fast stars can be off); a 1" chance neighbour this bright is very rare.
    close = df["gaia_match"].astype(bool).to_numpy() & has_pm.to_numpy() \
        & (df.get("gaia_sep_arcsec", pd.Series(np.nan, index=df.index)).to_numpy(float)
           <= cuts.get("gaia_close_sep_arcsec", 0.0)) \
        & (plx_snr >= cuts.get("gaia_close_plx_snr_min", np.inf)) & (abs_g < cuts["gaia_abs_g_star_max"])
    return (good & (bright | blue)).to_numpy() | close


def bright_nb_mask(df: pd.DataFrame, cuts: dict) -> np.ndarray:
    """True inside a bright Gaia star's halo (crossmatch_gaia.bright_neighbour).

    With bright_nb_max_g_minus_w2 set, the neighbour must also be brighter in G than
    the source is in W2 by more than that margin (G_nb - W2_src < value). A faint
    host star next to a redder companion (e.g. a white dwarf with an L dwarf) then
    no longer rejects the companion; ordinary stars are brighter still in W2 than in G.
    """
    ratio = df.get("bright_nb_ratio", pd.Series(np.nan, index=df.index)).to_numpy(float)
    m = ratio < cuts.get("bright_nb_min_ratio", 0.0)
    lim = cuts.get("bright_nb_max_g_minus_w2")
    if lim is not None:
        g = df.get("bright_nb_g", pd.Series(np.nan, index=df.index)).to_numpy(float)
        m &= (g - df["w2mpro"].to_numpy(float)) < lim
    return m & ~comoving_mask(df, cuts) & ~halo_mover_mask(df, cuts)


def halo_mover_mask(df: pd.DataFrame, cuts: dict) -> np.ndarray:
    """True for a fast, significant mover inside a halo whose motion is not the star's (v5).

    Halo residuals and side-detections either share the bright star's motion or have a weak
    one; a source moving >= halo_mover_pm_min_arcsec_yr at S/N >= halo_mover_snr_min, and
    differing from the star's Gaia motion by >= halo_mover_dpm_min_arcsec_yr, is kept
    (eps Indi B, 2MASS J1506+1321 and other nearby dwarfs were lost in halos).
    Gaia motions are mas/yr, CatWISE arcsec/yr: converted explicitly.
    """
    pm_min = cuts.get("halo_mover_pm_min_arcsec_yr")
    if pm_min is None:
        return np.zeros(len(df), bool)
    nra = C.mas_to_arcsec(df.get("bright_nb_pmra_mas_yr", pd.Series(np.nan, index=df.index)).to_numpy(float))
    nde = C.mas_to_arcsec(df.get("bright_nb_pmdec_mas_yr", pd.Series(np.nan, index=df.index)).to_numpy(float))
    dpm = np.hypot(df["pmra_arcsec_yr"].to_numpy(float) - np.nan_to_num(nra),
                   df["pmdec_arcsec_yr"].to_numpy(float) - np.nan_to_num(nde))
    return ((df["pm_arcsec_yr"].to_numpy(float) >= pm_min)
            & (df["pm_snr"].to_numpy(float) >= cuts.get("halo_mover_snr_min", 0.0))
            & (dpm >= cuts.get("halo_mover_dpm_min_arcsec_yr", 0.0)))


def comoving_mask(df: pd.DataFrame, cuts: dict) -> np.ndarray:
    """True where the source moves with its bright Gaia neighbour (v4 companion channel).

    The host must itself move (Gaia motion >= companion_host_pm_min_arcsec_yr) and the
    CatWISE motion must match it within max(companion_dpm_max_arcsec_yr,
    companion_dpm_frac * host motion). Such a source is kept as a possible companion
    instead of being dropped as halo contamination (GD 165B was lost that way).
    Gaia motions are mas/yr, CatWISE arcsec/yr: converted explicitly.
    """
    host_min = cuts.get("companion_host_pm_min_arcsec_yr")
    if host_min is None or "bright_nb_pmra_mas_yr" not in df:
        return np.zeros(len(df), bool)
    h_ra = C.mas_to_arcsec(df["bright_nb_pmra_mas_yr"].to_numpy(float))
    h_dec = C.mas_to_arcsec(df["bright_nb_pmdec_mas_yr"].to_numpy(float))
    h_pm = np.hypot(h_ra, h_dec)
    dpm = np.hypot(df["pmra_arcsec_yr"].to_numpy(float) - h_ra, df["pmdec_arcsec_yr"].to_numpy(float) - h_dec)
    tol = np.maximum(cuts["companion_dpm_max_arcsec_yr"], cuts["companion_dpm_frac"] * h_pm)
    with np.errstate(invalid="ignore"):
        return np.isfinite(dpm) & (h_pm >= host_min) & (dpm <= tol)


def untimely_rescue_mask(df: pd.DataFrame, cuts: dict) -> np.ndarray:
    """True where the unTimely re-measured motion (untimely_pm.py) passes the motion cuts.

    Only sources that were re-measured carry ut_* columns; everyone else gets False,
    so without the step (or with ut_pm_snr_min unset) the cuts are exactly CatWISE's.
    """
    snr_min = cuts.get("ut_pm_snr_min")
    if snr_min is None or "ut_pm_arcsec_yr" not in df:
        return np.zeros(len(df), bool)
    pm = df["ut_pm_arcsec_yr"].to_numpy(float)
    snr = df["ut_pm_snr"].to_numpy(float)
    n = df["ut_n_epochs"].fillna(0).to_numpy(float)
    with np.errstate(invalid="ignore"):
        return (pm >= cuts["pm_min_arcsec_yr"]) & (snr >= snr_min) & (n >= cuts.get("ut_min_epochs", 6))


def split_groups(ra_deg, dec_deg, radius_arcsec: float) -> np.ndarray:
    """Group ids: rows within radius_arcsec of each other (friends of friends) are one object.

    v5: CatWISE splits a fast mover into several rows a few arcsec apart (nb > 1). Those rows
    are one object, not a chain of separate movers (audit finding 1).
    """
    n = len(ra_deg)
    if n == 0 or not radius_arcsec:
        return np.arange(n)
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    c = SkyCoord(np.asarray(ra_deg, float) * u.deg, np.asarray(dec_deg, float) * u.deg)
    i, j, _, _ = c.search_around_sky(c, radius_arcsec * u.arcsec)
    g = coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n))
    return connected_components(g, directed=False)[1]


def chain_mask(df: pd.DataFrame, passes: dict, cuts: dict):
    """(chain, split_secondary) masks.

    chain: True for sources that pass every other cut but have >= chain_min_neighbours
    other such OBJECTS within chain_radius_arcsec. Rows within split_merge_arcsec of each
    other count as one object (v5), so a fast mover split into several rows is not its
    own chain.
    split_secondary: True for every row of such a group except the one with the highest
    W2 S/N, so one object gives one candidate (v5).

    On the dev field the main false-positive population was strings of very red
    (W1-W2 ~ 1.9) "movers" laid along a line over ~1 deg: residuals of a solar-system
    object's trail. Real nearby brown dwarfs are isolated at this survivor density
    (~1 per deg^2 => ~0.1 expected neighbours within 10').
    """
    r = cuts.get("chain_radius_arcsec", 0)
    out = np.zeros(len(df), bool)
    sec = np.zeros(len(df), bool)
    # catalogue-level fakes (inject.py) have no positions: the spatial cut does not apply
    if "ra_deg" not in df or "dec_deg" not in df:
        return out, sec
    ok = np.ones(len(df), bool)
    for name, v in passes.items():
        ok &= pd.Series(v).fillna(False).to_numpy(bool)
    s = np.where(ok)[0]
    if len(s) < 2:
        return out, sec
    ra = df["ra_deg"].to_numpy(float)[s]
    dec = df["dec_deg"].to_numpy(float)[s]
    grp = split_groups(ra, dec, cuts.get("split_merge_arcsec", 0))
    if cuts.get("split_merge_arcsec", 0):
        snr = df["w2snr"].to_numpy(float)[s] if "w2snr" in df else np.zeros(len(s))
        order = np.lexsort((-np.nan_to_num(snr, nan=-1), grp))
        first = np.ones(len(s), bool)
        first[order[1:]] = grp[order[1:]] != grp[order[:-1]]
        sec[s[~first]] = True
    if not r:
        return out, sec
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    c = SkyCoord(ra * u.deg, dec * u.deg)
    i, j, _, _ = c.search_around_sky(c, r * u.arcsec)
    keep = grp[i] != grp[j]
    # trail members share a colour; a real dwarf that happens to lie on a trail does not
    tol = cuts.get("chain_colour_tol_mag")
    if tol is not None:
        col = df["w1w2"].to_numpy(float)[s]
        dc = np.abs(col[i] - col[j])
        keep &= np.where(np.isfinite(dc), dc <= tol, True)
    # count distinct neighbouring objects (groups), not rows
    pairs = np.unique(np.stack([i[keep], grp[j[keep]]], axis=1), axis=0) if keep.any() else np.empty((0, 2), int)
    n = np.bincount(pairs[:, 0], minlength=len(s)) if len(pairs) else np.zeros(len(s), int)
    out[s[n >= cuts["chain_min_neighbours"]]] = True
    return out, sec


def apply_cuts(df: pd.DataFrame, cuts: dict) -> pd.DataFrame:
    df = add_derived(df, cuts)
    w1w2 = df["w1w2"].to_numpy(float)
    cold = pd.Series(np.where(np.isfinite(w1w2), w1w2 >= cuts.get("w1w2_cold", np.inf), True), index=df.index) \
        if cuts.get("w2_max_cold") is not None else pd.Series(False, index=df.index)
    df["cold_channel"] = cold.to_numpy() & (df["w2mpro"].to_numpy(float) > cuts["w2_max"])
    rescued = pd.Series(untimely_rescue_mask(df, cuts), index=df.index)
    df["pm_rescued_untimely"] = rescued.to_numpy() & ~((df["pm_arcsec_yr"] >= cuts["pm_min_arcsec_yr"])
                                                       & (df["pm_snr"] >= cuts["pm_snr_min"])).to_numpy()
    df["possible_companion"] = comoving_mask(df, cuts) & (df.get("bright_nb_ratio", pd.Series(np.nan, index=df.index))
                                                          .to_numpy(float) < cuts.get("bright_nb_min_ratio", 0.0))
    passes = {
        # clean = flag string matches the pattern (all zeros), whatever its length.
        # cc_flags is copied from AllWISE and is blank when CatWISE has no AllWISE
        # counterpart (common for fast movers): blank means "not flagged", not dirty.
        "flags": df["ab_flags"].astype(str).str.strip().str.fullmatch(cuts["ab_flags_clean"]).fillna(False)
                 & (df["cc_flags"].astype(str).str.strip().str.fullmatch(cuts["cc_flags_clean"]).fillna(False)
                    | df["cc_flags"].fillna("").astype(str).str.strip().isin(["", "None", "nan", "<NA>"])),
        # fast movers are often split into nb=3 blends (v4: max_nb_fast for pm >= fast_pm_arcsec_yr)
        "blend": ((df["nb"] <= cuts["max_nb"])
                  | ((df["nb"] <= cuts.get("max_nb_fast", cuts["max_nb"]))
                     & (df["pm_arcsec_yr"] >= cuts.get("fast_pm_arcsec_yr", np.inf))))
                 & (df["na"] <= cuts["max_na"]),
        # faint limit, plus a bright limit for saturated sources (bad astrometry)
        # v5 cold channel: T-coloured sources (W1-W2 >= w1w2_cold or no W1) may go fainter
        "w2_limit": ((df["w2mpro"] <= cuts["w2_max"]) | (cold & (df["w2mpro"] <= (cuts.get("w2_max_cold") or -np.inf))))
                    & (df["w2mpro"] >= cuts.get("w2_min", -np.inf)),
        "w2_snr": (df["w2snr"] >= cuts["w2snr_min"]) | (cold & (df["w2snr"] >= cuts.get("w2snr_min_cold", np.inf))),
        # v4: a source CatWISE measures too weakly can pass on its unTimely re-measurement
        "pm_min": (df["pm_arcsec_yr"] >= cuts["pm_min_arcsec_yr"]) | rescued,
        "pm_snr": (df["pm_snr"] >= cuts["pm_snr_min"]) | rescued,
        # W1 non-detections (NaN W1) count as red: they are the coldest objects
        "colour": pd.Series(np.where(np.isfinite(w1w2), w1w2 >= cuts["w1w2_min"], True), index=df.index),
        "gaia_star": pd.Series(~gaia_star_mask(df, cuts), index=df.index),
        # inside a bright Gaia star's halo (crossmatch_gaia.bright_neighbour); NaN = none
        "bright_nb": pd.Series(~bright_nb_mask(df, cuts), index=df.index),
    }
    chain, secondary = chain_mask(df, passes, cuts)
    passes["chain"] = pd.Series(~chain, index=df.index)
    # v5: rows of one split object are all kept (a real wide companion within the merge
    # radius, e.g. ULAS J1416+1348 9" from SDSS J1416+1348, must not be dropped); they are
    # flagged so reports can count objects rather than rows
    df["split_secondary"] = secondary
    first = np.full(len(df), "", dtype=object)
    allpass = np.ones(len(df), bool)
    for name in CUT_ORDER:
        ok = passes[name].fillna(False).to_numpy(bool)
        df[f"cut_{name}"] = ok
        first[(first == "") & ~ok] = name
        allpass &= ok
    df["first_failed_cut"] = first
    df["failed_cuts"] = [";".join(n for n in CUT_ORDER if not df[f"cut_{n}"].iat[i]) for i in range(len(df))]
    df["survivor"] = allpass
    return df


def rank(surv: pd.DataFrame) -> pd.DataFrame:
    # high H_W2 at red colour = intrinsically faint and nearby; sort by H_W2 then colour
    surv = surv.sort_values(["h_w2", "w1w2"], ascending=[False, False]).reset_index(drop=True)
    surv["rank"] = np.arange(1, len(surv) + 1)
    return surv


def load_xmatch(d, red: bool = True) -> pd.DataFrame:
    """xmatch.parquet (+ v5 xmatch_red.parquet) with unTimely motions merged in where measured."""
    xm = pd.read_parquet(d / "xmatch.parquet")
    if red and (d / "xmatch_red.parquet").exists():
        xm = pd.concat([xm.assign(red_query=False), pd.read_parquet(d / "xmatch_red.parquet").assign(red_query=True)],
                       ignore_index=True)
    uts = [pd.read_parquet(d / n) for n in ("untimely_pm.parquet", "untimely_red.parquet")
           if (d / n).exists() and (red or n == "untimely_pm.parquet")]
    if uts:  # v4: re-measured motions for borderline sources; v5: every red source
        ut = pd.concat(uts, ignore_index=True).drop_duplicates("source_id")
        xm = xm.merge(ut, on="source_id", how="left")
    return xm


def main() -> None:
    args = C.field_arg_parser(__doc__.splitlines()[0]).parse_args()
    cfg = C.load_pipeline_config()
    field = C.get_field(args.field)
    C.guard_test_field(field)
    d = C.derived_dir(field["name"])
    xm = load_xmatch(d, red=cfg["cuts"].get("use_red_query", False))
    df = apply_cuts(xm, cfg["cuts"])
    df.to_parquet(d / "cuts.parquet", index=False)
    surv = rank(df[df["survivor"]])
    surv.to_parquet(d / "survivors.parquet", index=False)
    counts = {n: int((~df[f"cut_{n}"]).sum()) for n in CUT_ORDER}
    print(f"{len(df)} pre-filtered -> {len(surv)} survivors; failures per cut: {counts}")


if __name__ == "__main__":
    main()
