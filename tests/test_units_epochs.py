import numpy as np
import pytest

import common as C
GAIA_EP = C.load_pipeline_config()["epochs"]["gaia_jyear"]


def test_mas_arcsec_conversion():
    assert C.mas_to_arcsec(1000.0) == pytest.approx(1.0)
    assert C.mas_to_arcsec(100.0) == pytest.approx(0.1)
    assert C.arcsec_to_mas(0.1) == pytest.approx(100.0)
    x = np.array([-523.1, 0.0, 12.5])
    assert np.allclose(C.arcsec_to_mas(C.mas_to_arcsec(x)), x)


def test_gaia_pm_in_crossmatch_is_converted():
    """A Gaia source with pmra=1000 mas/yr must equal a CatWISE pmra of 1 arcsec/yr."""
    import pandas as pd
    from crossmatch_gaia import crossmatch
    cfg = C.load_pipeline_config()
    cw = pd.DataFrame({"ra_deg": [10.0], "dec_deg": [0.0], "pmra_arcsec_yr": [1.0], "pmdec_arcsec_yr": [0.0],
                       "sig_pmra_arcsec_yr": [0.01], "sig_pmdec_arcsec_yr": [0.01]})
    dt = GAIA_EP - C.mjd_to_jyear(57170.0)
    ra16, dec16 = C.propagate([10.0], [0.0], [1.0], [0.0], dt)
    gaia = pd.DataFrame({"gaia_source_id": [1], "gaia_ra_deg": ra16, "gaia_dec_deg": dec16,
                         "gaia_ref_epoch_jyear": [GAIA_EP], "gaia_plx_mas": [50.0], "gaia_plx_err_mas": [0.1],
                         "gaia_pmra_mas_yr": [1000.0], "gaia_pmdec_mas_yr": [0.0],
                         "gaia_pmra_err_mas_yr": [0.1], "gaia_pmdec_err_mas_yr": [0.1],
                         "gaia_g": [18.0], "gaia_bp": [21.0], "gaia_rp": [16.0], "gaia_ruwe": [1.0]})
    out = crossmatch(cw, gaia, cfg)
    assert out["gaia_match"].iat[0]
    assert out["gaia_dpm_arcsec_yr"].iat[0] == pytest.approx(0.0, abs=1e-9)
    assert not out["gaia_pm_mismatch"].iat[0]
    assert out["gaia_pm_total_arcsec_yr"].iat[0] == pytest.approx(1.0)


def test_total_pm_and_error():
    assert C.total_pm(3.0, 4.0) == pytest.approx(5.0)
    # error of 5 from (3,4) with equal sigmas s is s
    assert C.total_pm_error(3.0, 4.0, 0.1, 0.1) == pytest.approx(0.1)


def test_reduced_proper_motion():
    # mu = 1"/yr -> H = W2 + 5
    assert C.reduced_pm_w2(14.0, 1.0) == pytest.approx(19.0)
    assert C.reduced_pm_w2(14.0, 0.1) == pytest.approx(14.0)


def test_abs_mag_from_parallax():
    # 100 mas = 10 pc -> M = m
    assert C.abs_mag_from_parallax(15.0, 100.0) == pytest.approx(15.0)
    assert C.abs_mag_from_parallax(15.0, 10.0) == pytest.approx(10.0)


def test_mjd_to_jyear():
    assert C.mjd_to_jyear(51544.5) == pytest.approx(2000.0)
    assert C.mjd_to_jyear(57170.0) == pytest.approx(2015.4018, abs=1e-4)  # (57170-51544.5)/365.25


def test_propagate_north_and_east():
    ra, dec = C.propagate([100.0], [0.0], [0.0], [1.0], 10.0)
    assert dec[0] * 3600 == pytest.approx(10.0, rel=1e-6)
    ra, dec = C.propagate([100.0], [60.0], [1.0], [0.0], 10.0)
    sep = C.angsep_deg(100.0, 60.0, ra[0], dec[0]) * 3600
    assert sep == pytest.approx(10.0, rel=1e-5)
    assert (ra[0] - 100.0) * 3600 == pytest.approx(20.0, rel=1e-3)  # 10"/cos(60)


def test_propagate_wraps_ra_and_handles_nan_motion():
    ra, _ = C.propagate([359.9999], [0.0], [3.6], [0.0], 1.0)
    assert 0 <= ra[0] < 0.01
    ra, dec = C.propagate([10.0], [5.0], [np.nan], [np.nan], 5.0)
    assert ra[0] == pytest.approx(10.0) and dec[0] == pytest.approx(5.0)


def test_cap_area():
    assert C.cap_area_deg2(5.642) == pytest.approx(100.0, rel=0.01)
    assert C.cap_area_deg2(180.0) == pytest.approx(41252.96, rel=1e-4)


@pytest.mark.parametrize("field", [
    {"ra_deg": 160.0, "dec_deg": 45.0, "radius_deg": 5.642},
    {"ra_deg": 2.0, "dec_deg": -30.0, "radius_deg": 5.642},   # wraps RA=0
    {"ra_deg": 200.0, "dec_deg": 80.0, "radius_deg": 5.642},  # near the pole
])
def test_tiles_partition_field(field):
    tiles = C.field_tiles(field, 2.0)
    rng = np.random.default_rng(0)
    r = np.radians(field["radius_deg"]) * np.sqrt(rng.uniform(0, 1, 3000)) * 0.999
    pa = rng.uniform(0, 2 * np.pi, 3000)
    ra, dec = C.propagate(np.full(3000, field["ra_deg"]), np.full(3000, field["dec_deg"]),
                          np.degrees(r) * 3600 * np.sin(pa), np.degrees(r) * 3600 * np.cos(pa), 1.0)
    hits = np.zeros(3000, int)
    for t in tiles:
        rin = (ra >= t["ra_min"]) & (ra < t["ra_max"]) if t["ra_min"] <= t["ra_max"] else \
            (ra >= t["ra_min"]) | (ra < t["ra_max"])
        hits += rin & (dec >= t["dec_min"]) & (dec < t["dec_max"])
    assert (hits == 1).all()


def test_bright_neighbour_halo_excludes_own_match():
    """A faint source 6" from a G=12 star is inside its halo; a source whose only bright
    neighbour is its own Gaia counterpart is not."""
    import pandas as pd
    from crossmatch_gaia import crossmatch, halo_radius_arcsec
    cfg = C.load_pipeline_config()
    assert halo_radius_arcsec(cfg["crossmatch"]["halo_g_ref"], cfg) == pytest.approx(cfg["crossmatch"]["halo_r0_arcsec"])
    dt = GAIA_EP - C.mjd_to_jyear(57170.0)
    cw = pd.DataFrame({"ra_deg": [10.0, 20.0], "dec_deg": [0.0, 0.0], "pmra_arcsec_yr": [0.3, 0.0],
                       "pmdec_arcsec_yr": [0.0, 0.0], "sig_pmra_arcsec_yr": [0.01, 0.01],
                       "sig_pmdec_arcsec_yr": [0.01, 0.01]})
    ra16, _ = C.propagate([10.0], [0.0], [0.3], [0.0], dt)
    gaia = pd.DataFrame({"gaia_source_id": [1, 2], "gaia_ra_deg": [ra16[0] + 6.0 / 3600, 20.0],
                         "gaia_dec_deg": [0.0, 0.0], "gaia_ref_epoch_jyear": [GAIA_EP, GAIA_EP],
                         "gaia_plx_mas": [5.0, 5.0], "gaia_plx_err_mas": [0.1, 0.1],
                         "gaia_pmra_mas_yr": [0.0, 0.0], "gaia_pmdec_mas_yr": [0.0, 0.0],
                         "gaia_pmra_err_mas_yr": [0.1, 0.1], "gaia_pmdec_err_mas_yr": [0.1, 0.1],
                         "gaia_g": [12.0, 12.0], "gaia_bp": [12.5, 12.5], "gaia_rp": [11.5, 11.5],
                         "gaia_ruwe": [1.0, 1.0]})
    out = crossmatch(cw, gaia, cfg)
    assert out["bright_nb_sep_arcsec"].iat[0] == pytest.approx(6.0, abs=0.05)
    assert out["bright_nb_ratio"].iat[0] < 1.0
    assert out["gaia_match"].iat[1] and np.isnan(out["bright_nb_ratio"].iat[1])


def test_tap_row_cap_is_treated_as_truncation():
    """A result exactly at a server's silent row cap (e.g. ESA sync 50,000) must not be cached as complete."""
    import pandas as pd
    C.check_row_cap(pd.DataFrame({"a": range(49_999)}), 2_000_000)
    for n in (50_000, 20_000):
        with pytest.raises(RuntimeError):
            C.check_row_cap(pd.DataFrame({"a": range(n)}), 2_000_000)
    with pytest.raises(RuntimeError):
        C.check_row_cap(pd.DataFrame({"a": range(10)}), 10)
