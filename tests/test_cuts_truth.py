import numpy as np
import pandas as pd
import pytest

import common as C
GAIA_EP = C.load_pipeline_config()["epochs"]["gaia_jyear"]
from select_candidates import apply_cuts
import truth as T

CFG = C.load_pipeline_config()


def base_row(**kw):
    r = {"source_id": "s", "ra_deg": 10.0, "dec_deg": 10.0, "w1mpro": 15.0, "w2mpro": 14.0,
         "w1sigmpro": 0.03, "w2sigmpro": 0.03, "w2snr": 30.0,
         "pmra_arcsec_yr": 0.3, "pmdec_arcsec_yr": 0.0, "sig_pmra_arcsec_yr": 0.02, "sig_pmdec_arcsec_yr": 0.02,
         "ab_flags": "00", "cc_flags": "0000", "nb": 1, "na": 0,
         "gaia_match": False, "gaia_pm_mismatch": False, "gaia_g": np.nan, "gaia_rp": np.nan,
         "gaia_plx_mas": np.nan, "gaia_plx_err_mas": np.nan,
         "gaia_pmra_mas_yr": np.nan, "gaia_pmdec_mas_yr": np.nan}
    r.update(kw)
    return r


@pytest.mark.parametrize("kw,cut", [
    ({}, ""),
    ({"ab_flags": "d0"}, "flags"),
    ({"cc_flags": "D000"}, "flags"),
    ({"cc_flags": "H000"}, ""),  # v4: AllWISE halo flag counts as clean
    ({"cc_flags": ""}, ""),  # blank = no AllWISE counterpart, not flagged
    ({"nb": 3}, "blend"),
    ({"w2mpro": 17.0, "w1mpro": 18.0}, "w2_limit"),
    ({"w2snr": 5.0}, "w2_snr"),
    ({"pmra_arcsec_yr": 0.05}, "pm_min"),
    ({"sig_pmra_arcsec_yr": 0.2, "sig_pmdec_arcsec_yr": 0.2}, "pm_snr"),
    ({"w1mpro": 14.05}, "colour"),
    ({"w2mpro": 7.5, "w1mpro": 8.5}, "w2_limit"),  # saturated
    # same star (0.5"), strong parallax, M_G 11: a star even though the motions disagree
    ({"gaia_match": True, "gaia_pm_mismatch": True, "gaia_sep_arcsec": 0.5, "gaia_g": 12.0, "gaia_rp": 11.0,
      "gaia_plx_mas": 20.0, "gaia_plx_err_mas": 0.1, "gaia_pmra_mas_yr": 100.0, "gaia_pmdec_mas_yr": 0.0}, "gaia_star"),
    ({"w1mpro": np.nan}, ""),  # W1 dropout counts as red
    ({"gaia_match": True, "gaia_g": 12.0, "gaia_rp": 11.5, "gaia_plx_mas": 20.0, "gaia_plx_err_mas": 0.1,
      "gaia_pmra_mas_yr": 300.0, "gaia_pmdec_mas_yr": 0.0}, "gaia_star"),
    # 2-parameter Gaia neighbour (no motion), blue: may be unrelated, so it must not reject
    ({"gaia_match": True, "gaia_g": 20.5, "gaia_rp": 19.9, "gaia_plx_mas": np.nan, "gaia_plx_err_mas": np.nan}, ""),
    # flag strings of other lengths: all zeros is clean
    ({"cc_flags": "00"}, ""),
    ({"ab_flags": " 00 "}, ""),
    # bright L dwarf in Gaia: red G-RP, faint M_G -> kept
    ({"gaia_match": True, "gaia_g": 19.0, "gaia_rp": 17.4, "gaia_plx_mas": 50.0, "gaia_plx_err_mas": 0.5}, ""),
    # Gaia match with inconsistent motion is not used to reject
    ({"gaia_match": True, "gaia_pm_mismatch": True, "gaia_g": 12.0, "gaia_rp": 11.5,
      "gaia_plx_mas": 20.0, "gaia_plx_err_mas": 0.1}, ""),
])
def test_each_cut(kw, cut):
    out = apply_cuts(pd.DataFrame([base_row(**kw)]), CFG["cuts"])
    assert out["first_failed_cut"].iat[0] == cut
    assert out["survivor"].iat[0] == (cut == "")


def test_sys_floor_lowers_snr():
    out = apply_cuts(pd.DataFrame([base_row(sig_pmra_arcsec_yr=0.0, sig_pmdec_arcsec_yr=0.0)]), CFG["cuts"])
    assert out["sig_pm_arcsec_yr"].iat[0] == pytest.approx(CFG["cuts"]["pm_sys_floor_arcsec_yr"])


def test_designation_parse():
    ra, dec = T.designation_to_radec("CWISE J104131.85+465448.4")
    assert ra == pytest.approx(15 * (10 + 41 / 60 + 31.85 / 3600))
    assert dec == pytest.approx(46 + 54 / 60 + 48.4 / 3600)
    ra, dec = T.designation_to_radec("CWISE J000001.00-000030.0")
    assert dec == pytest.approx(-30 / 3600)


@pytest.mark.parametrize("s,c", [("L3.5", "L"), ("sdT2", "T"), ("T7 pec", "T"), ("Y0", "Y"),
                                 ("M9", ""), (None, ""), ("L", ""), ("d/sdL7", "L")])
def test_spt_class(s, c):
    assert T.spt_class(s) == c


def make_refs(rows):
    df = pd.DataFrame(rows, columns=["ref_name", "ref_list", "ra_deg", "dec_deg", "epoch_jyear",
                                     "pmra_arcsec_yr", "pmdec_arcsec_yr", "spt", "spt_class", "ref_w2_mag"])
    df["in_ucs"], df["in_byw"] = True, False
    return df


def test_scoring_counts_and_epoch_gap():
    field = {"name": "t", "ra_deg": 10.0, "dec_deg": 10.0, "radius_deg": 1.0}
    jy = float(C.mjd_to_jyear(CFG["epochs"]["catwise_mjd"]))
    # three known objects; A recovered, B fails pm_snr, C missing from CatWISE, D outside field
    # A moves 1"/yr: its 2000 position is ~15" from CatWISE's; matching must propagate
    a_ra2000, a_dec2000 = C.propagate([10.0], [10.0], [0.0], [-1.0], 2000.0 - jy)
    refs = make_refs([
        ["A", "UCS", a_ra2000[0], a_dec2000[0], 2000.0, 0.0, -1.0, "T5", "T", 14.0],
        ["B", "UCS", 10.2, 10.0, jy, 0.3, 0.0, "L5", "L", 14.0],
        ["C", "UCS", 10.4, 10.0, jy, 0.3, 0.0, "L5", "L", 18.0],
        ["D", "UCS", 30.0, 10.0, jy, 0.3, 0.0, "L5", "L", 14.0],
    ])
    cw = pd.DataFrame([
        base_row(source_id="a", ra_deg=10.0, dec_deg=10.0, pmra_arcsec_yr=0.0, pmdec_arcsec_yr=-1.0, w1mpro=16.0),
        base_row(source_id="b", ra_deg=10.2, dec_deg=10.0, sig_pmra_arcsec_yr=0.3, sig_pmdec_arcsec_yr=0.3),
        base_row(source_id="x", ra_deg=9.8, dec_deg=10.0, w1mpro=16.0),  # unlisted survivor
    ])
    cuts_df = apply_cuts(cw, CFG["cuts"])
    known, surv = T.score(field, CFG, refs, cuts_df)
    k = known.set_index("ref_name")
    assert set(k.index) == {"A", "B", "C"}
    assert k.at["A", "catwise_source_id"] == "a" and k.at["A", "recovered"]
    assert not k.at["B", "recovered"] and k.at["B", "miss_reason"] == T.REASON_TEXT["pm_snr"]
    assert pd.isna(k.at["C", "catwise_source_id"]) and k.at["C", "miss_reason"] == T.PREFILTER_REASON
    assert bool(k.at["A", "inside_limits"]) and bool(k.at["B", "inside_limits"]) and not bool(k.at["C", "inside_limits"])
    s = surv.set_index("source_id")
    assert s.at["a", "label"] == "known" and s.at["x", "label"] == "unknown"
    assert "b" not in s.index


def test_merge_refs_dedupes_across_lists():
    jy = float(C.mjd_to_jyear(CFG["epochs"]["catwise_mjd"]))
    ucs = make_refs([["U1", "UltracoolSheet", 50.0, 20.0, jy, 0.1, 0.0, "L1", "L", 13.0]]).drop(columns=["in_ucs", "in_byw"])
    byw = make_refs([["B1", "BYW", 50.0 + 0.5 / 3600, 20.0, jy, 0.1, 0.0, "L", "L", 13.0],
                     ["B2", "BYW", 51.0, 20.0, jy, 0.1, 0.0, "T", "T", 15.0]]).drop(columns=["in_ucs", "in_byw"])
    m = T.merge_refs(ucs, byw, jy, 3.0)
    assert len(m) == 2
    assert bool(m.loc[m.ref_name == "U1", "in_byw"].iat[0])


TEST_SKY = {"ra_deg": 215.0, "dec_deg": 35.0, "radius_deg": 5.642, "role": "test"}


def test_test_field_guard_refuses_when_not_frozen(monkeypatch):
    monkeypatch.setattr(C, "prereg_is_frozen", lambda: (False, "not frozen"))
    monkeypatch.setattr(C, "committed_test_fields", lambda: [TEST_SKY])
    with pytest.raises(SystemExit):
        C.guard_test_field(dict(TEST_SKY, name="test"))
    # renaming test sky as a dev field does not get round the guard
    with pytest.raises(SystemExit):
        C.guard_test_field({"name": "sneaky", "role": "dev", "ra_deg": 218.0, "dec_deg": 36.0, "radius_deg": 2.0})
    C.guard_test_field({"name": "dev", "role": "dev", "ra_deg": 160.0, "dec_deg": 45.0, "radius_deg": 5.642})


def test_freeze_needs_exact_marker_line_and_hashes(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "REPO", tmp_path)
    (tmp_path / "prereg").mkdir()
    (tmp_path / "config").mkdir()
    for f in C.FROZEN_FILES:
        (tmp_path / f).write_text("x: 1\n")
    tm = tmp_path / "prereg" / "thresholds.md"
    tm.write_text("We will write STATUS: FROZEN later.\n")
    assert not C.prereg_is_frozen()[0]
    tm.write_text("STATUS: FROZEN\n")
    ok, why = C.prereg_is_frozen()
    assert not ok and "sha256" in why
    tm.write_text("STATUS: FROZEN\n" + "".join(f"{f} sha256: {'0' * 64}\n" for f in C.FROZEN_FILES))
    ok, why = C.prereg_is_frozen()
    assert not ok and "changed" in why


def test_tap_bytes_decoded_even_if_first_is_masked():
    df = pd.DataFrame({"AB_FLAGS": [None, b"00", b"d0"], "x": [1, 2, 3]})
    out = C.tidy_tap_frame(df)
    assert list(out["ab_flags"])[1:] == ["00", "d0"]


def test_gaia_source_id_keeps_int64_precision():
    from crossmatch_gaia import crossmatch
    big = 4295806720123456789
    cw = pd.DataFrame({"ra_deg": [10.0, 20.0], "dec_deg": [0.0, 0.0], "pmra_arcsec_yr": [0.0, 0.0],
                       "pmdec_arcsec_yr": [0.0, 0.0], "sig_pmra_arcsec_yr": [0.01] * 2, "sig_pmdec_arcsec_yr": [0.01] * 2})
    gaia = pd.DataFrame({"gaia_source_id": [big], "gaia_ra_deg": [10.0], "gaia_dec_deg": [0.0],
                         "gaia_ref_epoch_jyear": [GAIA_EP], "gaia_plx_mas": [1.0], "gaia_plx_err_mas": [0.1],
                         "gaia_pmra_mas_yr": [0.0], "gaia_pmdec_mas_yr": [0.0], "gaia_pmra_err_mas_yr": [0.1],
                         "gaia_pmdec_err_mas_yr": [0.1], "gaia_g": [15.0], "gaia_bp": [15.5], "gaia_rp": [14.5],
                         "gaia_ruwe": [1.0]})
    out = crossmatch(cw, gaia, CFG)
    assert out["gaia_source_id"].iat[0] == big and pd.isna(out["gaia_source_id"].iat[1])


def test_duplicates_collapse_and_no_pm_reference_matches():
    field = {"name": "t", "ra_deg": 10.0, "dec_deg": 10.0, "radius_deg": 1.0}
    jy = float(C.mjd_to_jyear(CFG["epochs"]["catwise_mjd"]))
    # E: listed twice at the same place (binary components) -> one known object
    # F: no motion in the reference list, J2000 position 15" from its CatWISE position
    f_ra, f_dec = C.propagate([10.3], [10.0], [0.0], [1.0], 2000.0 - jy)
    refs = make_refs([
        ["E1", "UCS", 10.1, 10.0, jy, 0.3, 0.0, "L5", "L", 14.0],
        ["E2", "UCS", 10.1, 10.0, jy, 0.3, 0.0, "L6", "L", 14.0],
        ["F", "UCS", f_ra[0], f_dec[0], 2000.0, np.nan, np.nan, "T6", "T", 14.0],
    ])
    cw = pd.DataFrame([base_row(source_id="e", ra_deg=10.1, dec_deg=10.0),
                       base_row(source_id="f", ra_deg=10.3, dec_deg=10.0, pmra_arcsec_yr=0.0, pmdec_arcsec_yr=1.0,
                                w1mpro=16.0)])
    known, _ = T.score(field, CFG, refs, apply_cuts(cw, CFG["cuts"]))
    k = known.set_index("ref_name")
    assert len(known) == 2 and k.at["E1", "also_matched"] == "E2"
    assert k.at["F", "catwise_source_id"] == "f"


def test_cache_never_requeries(tmp_path, monkeypatch):
    monkeypatch.setenv("BM_DATA", str(tmp_path))
    calls = []
    df = pd.DataFrame({"a": [1, 2]})
    run = lambda: (calls.append(1), df)[1]
    C.cached_query("k", "SELECT 1", run, name="n")
    out = C.cached_query("k", "SELECT 1", run, name="n")
    assert len(calls) == 1 and list(out["a"]) == [1, 2]
    with pytest.raises(RuntimeError):
        C.cached_query("k", "SELECT 2", run, name="n")


def test_split_fast_mover_rows_are_one_known_object():
    """CatWISE can split one fast mover into several rows: recovered if any survives,
    and the extra rows are not counted as unknown candidates."""
    field = {"name": "t", "ra_deg": 10.0, "dec_deg": 10.0, "radius_deg": 1.0}
    jy = float(C.mjd_to_jyear(CFG["epochs"]["catwise_mjd"]))
    refs = make_refs([["A", "UCS", 10.0, 10.0, jy, 2.0, 0.5, "T8", "T", 13.6]])
    cw = pd.DataFrame([
        base_row(source_id="a1", ra_deg=10.0, dec_deg=10.0, nb=4, pmra_arcsec_yr=2.0, pmdec_arcsec_yr=0.5, w1mpro=16.5),
        base_row(source_id="a2", ra_deg=10.0003, dec_deg=10.0, pmra_arcsec_yr=2.3, pmdec_arcsec_yr=0.5, w1mpro=16.5),
        base_row(source_id="a3", ra_deg=10.0006, dec_deg=10.0, pmra_arcsec_yr=2.7, pmdec_arcsec_yr=0.7, w1mpro=16.5),
    ])
    known, surv = T.score(field, CFG, refs, apply_cuts(cw, CFG["cuts"]))
    assert bool(known["recovered"].iat[0]) and known["catwise_source_id"].iat[0] == "a2"
    assert known["n_catwise_rows"].iat[0] == 3
    assert set(surv["label"]) == {"known"} and len(surv) == 2


def test_chain_cut_removes_strings_of_movers_but_not_isolated_ones():
    rows = [base_row(source_id=f"c{i}", ra_deg=10.0 + 0.02 * i, dec_deg=10.0) for i in range(4)]
    rows.append(base_row(source_id="iso", ra_deg=12.0, dec_deg=10.0))
    out = apply_cuts(pd.DataFrame(rows), CFG["cuts"]).set_index("source_id")
    assert not out.loc[["c0", "c1", "c2", "c3"], "survivor"].any()
    assert set(out.loc[["c0", "c3"], "first_failed_cut"]) == {"chain"}
    assert out.at["iso", "survivor"]


def test_chain_cut_spares_a_differently_coloured_source_on_a_trail():
    rows = [base_row(source_id=f"c{i}", ra_deg=10.0 + 0.02 * i, dec_deg=10.0, w1mpro=16.0) for i in range(4)]  # W1-W2=2
    rows.append(base_row(source_id="L0", ra_deg=10.03, dec_deg=10.001, w1mpro=14.2))  # W1-W2=0.2
    out = apply_cuts(pd.DataFrame(rows), CFG["cuts"]).set_index("source_id")
    assert out.at["L0", "survivor"] and not out.at["c1", "survivor"]


def test_image_metrics_flag_gradient_and_empty_position():
    import vet as V
    rng = np.random.default_rng(1)
    yy, xx = np.mgrid[:64, :64]
    star = 200 * np.exp(-((yy - 31.5) ** 2 + (xx - 31.5) ** 2) / (2 * 1.2 ** 2))
    clean = {"neo6": {"w2": rng.normal(0, 1, (64, 64)) + star}}
    halo = {"neo6": {"w2": rng.normal(0, 1, (64, 64)) + star + 0.5 * xx}}
    empty = {"neo6": {"w2": rng.normal(0, 1, (64, 64))}}
    assert V.image_label(V.image_metrics(clean), CFG) == ""
    assert "gradient" in V.image_label(V.image_metrics(halo), CFG)
    assert "no clear" in V.image_label(V.image_metrics(empty), CFG)
    gal = 40 * np.exp(-((yy - 31.5) ** 2 / (2 * 5.0 ** 2) + (xx - 31.5) ** 2 / (2 * 2.5 ** 2)))
    galaxy = {"neo6": {"w1": rng.normal(0, 1, (64, 64)) + gal, "w2": rng.normal(0, 1, (64, 64)) + gal}}
    point = {"neo6": {"w1": rng.normal(0, 1, (64, 64)) + star, "w2": rng.normal(0, 1, (64, 64)) + star}}
    assert "extended" in V.image_label(V.image_metrics(galaxy), CFG)
    assert V.image_label(V.image_metrics(point), CFG) == ""


def test_halo_cut_spares_red_companion_of_faint_host():
    # GD 165B-like: inside the halo of a G=14.3 host, but the source is brighter in W2
    kw = {"bright_nb_ratio": 0.4, "bright_nb_g": 14.3}
    comp = apply_cuts(pd.DataFrame([base_row(w2mpro=13.3, w1mpro=13.6, **kw)]), CFG["cuts"])
    assert comp["survivor"].iat[0]
    # faint source next to a G=12 star: rejected
    faint = apply_cuts(pd.DataFrame([base_row(w2mpro=15.0, w1mpro=15.5, bright_nb_ratio=0.4, bright_nb_g=12.0)]), CFG["cuts"])
    assert faint["first_failed_cut"].iat[0] == "bright_nb"
