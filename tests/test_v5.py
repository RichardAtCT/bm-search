"""v5 additions: split rows count as one object in the chain cut; fast movers survive halos."""
import numpy as np
import pandas as pd

from select_candidates import apply_cuts, split_groups
from test_cuts_truth import base_row, CFG


def test_split_groups_arcsec():
    # rows 3" and 10" apart join one group (friends of friends); a row 60" away does not
    d = 1 / 3600
    g = split_groups([10.0, 10.0, 10.0, 10.0], [10.0, 10.0 + 3 * d, 10.0 + 13 * d, 10.0 + 73 * d], 15.0)
    assert g[0] == g[1] == g[2] and g[3] != g[0]


def test_split_fast_mover_is_not_a_chain():
    # one fast mover split into three rows within a few arcsec: v4 counted 2 neighbours each
    d = 1 / 3600
    rows = [base_row(source_id=f"r{i}", dec_deg=10.0 + i * 4 * d, pmra_arcsec_yr=2.0, nb=3) for i in range(3)]
    v5 = apply_cuts(pd.DataFrame(rows), CFG["cuts"])
    assert v5["survivor"].all()
    assert v5["split_secondary"].sum() == 2
    v4 = apply_cuts(pd.DataFrame(rows), dict(CFG["cuts"], split_merge_arcsec=0.0))
    assert not v4["survivor"].any()


def test_real_chain_still_cut():
    # three separate same-coloured movers 2' apart: a trail, still removed
    rows = [base_row(source_id=f"t{i}", dec_deg=10.0 + i * 120 / 3600) for i in range(3)]
    assert not apply_cuts(pd.DataFrame(rows), CFG["cuts"])["survivor"].any()


def test_halo_mover_kept_only_with_own_motion():
    cuts = dict(CFG["cuts"], halo_mover_pm_min_arcsec_yr=0.5, halo_mover_snr_min=20.0,
                halo_mover_dpm_min_arcsec_yr=0.2)
    halo = dict(bright_nb_ratio=0.3, bright_nb_g=8.0, w2mpro=12.0, w1mpro=13.0)
    fast = base_row(**halo, pmra_arcsec_yr=1.0, bright_nb_pmra_mas_yr=5.0, bright_nb_pmdec_mas_yr=0.0)
    # a slow source in the halo of a near-static star: ordinary halo contamination, rejected
    slow = base_row(**halo, pmra_arcsec_yr=0.3, bright_nb_pmra_mas_yr=5.0, bright_nb_pmdec_mas_yr=0.0)
    out = apply_cuts(pd.DataFrame([fast, slow]), cuts)
    assert list(out["survivor"]) == [True, False]


def test_cold_channel_off_with_none():
    import pandas as pd
    from select_candidates import apply_cuts
    import common as C
    cuts = dict(C.load_pipeline_config()["cuts"], w2_max_cold=None)
    df = pd.DataFrame({"source_id": ["a"], "ra_deg": [10.0], "dec_deg": [0.0], "w1mpro": [17.5], "w2mpro": [15.8],
                       "w1w2": [1.7], "w2snr": [12.0], "pmra_arcsec_yr": [0.3], "pmdec_arcsec_yr": [0.0],
                       "sig_pmra_arcsec_yr": [0.02], "sig_pmdec_arcsec_yr": [0.02], "nb": [1], "na": [0],
                       "ab_flags": ["00"], "cc_flags": ["0000"]})
    out = apply_cuts(df, cuts)
    assert not bool(out["cut_w2_limit"].iat[0])
