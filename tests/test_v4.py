"""v4 additions: companion channel, unTimely rescue, unTimely motion fit units."""
import numpy as np
import pandas as pd

import common as C
from select_candidates import apply_cuts, comoving_mask, untimely_rescue_mask
import untimely_pm as U
from test_cuts_truth import base_row, CFG


def test_comoving_companion_survives_halo():
    halo = dict(bright_nb_ratio=0.3, bright_nb_g=10.0, w2mpro=14.0, w1mpro=15.0)
    # host moves 300 mas/yr east, source 0.3"/yr east: co-moving -> kept
    co = base_row(**halo, bright_nb_pmra_mas_yr=300.0, bright_nb_pmdec_mas_yr=0.0)
    # host static: ordinary halo contamination -> rejected
    st = base_row(**halo, bright_nb_pmra_mas_yr=1.0, bright_nb_pmdec_mas_yr=0.0)
    out = apply_cuts(pd.DataFrame([co, st]), CFG["cuts"])
    assert list(out["survivor"]) == [True, False]
    assert list(out["possible_companion"]) == [True, False]


def test_comoving_tolerance_units():
    # host 1000 mas/yr = 1"/yr; 20% tolerance = 0.2"/yr; source differs by 0.15"/yr -> match
    df = pd.DataFrame([base_row(pmra_arcsec_yr=0.85, bright_nb_pmra_mas_yr=1000.0, bright_nb_pmdec_mas_yr=0.0)])
    assert comoving_mask(df, CFG["cuts"])[0]
    df = pd.DataFrame([base_row(pmra_arcsec_yr=0.7, bright_nb_pmra_mas_yr=1000.0, bright_nb_pmdec_mas_yr=0.0)])
    assert not comoving_mask(df, CFG["cuts"])[0]


def test_untimely_rescue():
    weak = dict(sig_pmra_arcsec_yr=0.1, sig_pmdec_arcsec_yr=0.1)  # CatWISE S/N 3
    good = base_row(**weak, ut_pm_arcsec_yr=0.3, ut_pm_snr=8.0, ut_n_epochs=16)
    few = base_row(**weak, ut_pm_arcsec_yr=0.3, ut_pm_snr=8.0, ut_n_epochs=4)
    slow = base_row(**weak, ut_pm_arcsec_yr=0.05, ut_pm_snr=8.0, ut_n_epochs=16)
    none = base_row(**weak)
    out = apply_cuts(pd.DataFrame([good, few, slow, none]), CFG["cuts"])
    assert list(out["survivor"]) == [True, False, False, False]
    assert list(out["pm_rescued_untimely"]) == [True, False, False, False]


def test_no_untimely_columns_means_catwise_only():
    df = pd.DataFrame([base_row()])
    assert not untimely_rescue_mask(df, CFG["cuts"]).any()


def test_fit_motion_recovers_known_motion():
    """Synthetic epochs: 0.2"/yr east, 0.1"/yr south, 0.05" noise; result in arcsec/yr."""
    rng = np.random.default_rng(1)
    src = pd.Series(dict(ra_deg=50.0, dec_deg=60.0, pmra_arcsec_yr=0.18, pmdec_arcsec_yr=-0.08))
    mjd = 57170.0 + np.linspace(-5, 5, 16) * U.DAYS_PER_YEAR
    t = (mjd - 57170.0) / U.DAYS_PER_YEAR
    x = 0.2 * t + rng.normal(0, 0.05, 16)
    y = -0.1 * t + rng.normal(0, 0.05, 16)
    det = pd.DataFrame(dict(ra=50.0 + x / 3600.0 / np.cos(np.deg2rad(60.0)), dec=60.0 + y / 3600.0,
                            dx=np.full(16, 0.05 / U.UNWISE_PIX_ARCSEC), dy=np.full(16, 0.05 / U.UNWISE_PIX_ARCSEC),
                            flags_unwise=np.zeros(16), mjd=mjd))
    ut = dict(CFG["untimely"], pos_floor_arcsec=0.0)
    r = U.fit_motion(src, det, ut)
    assert r["ut_n_epochs"] == 16
    assert abs(r["ut_pmra_arcsec_yr"] - 0.2) < 0.02
    assert abs(r["ut_pmdec_arcsec_yr"] + 0.1) < 0.02
    assert r["ut_pm_snr"] > 10


def test_fast_mover_may_be_a_three_way_blend():
    fast = base_row(nb=3, pmra_arcsec_yr=0.8)
    slow = base_row(nb=3, pmra_arcsec_yr=0.3)
    out = apply_cuts(pd.DataFrame([fast, slow]), CFG["cuts"])
    assert list(out["survivor"]) == [True, False]
    assert out["first_failed_cut"].iat[1] == "blend"
