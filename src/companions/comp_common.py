"""Shared helpers for the wide-companion search. Units in names: mas/yr, arcsec, deg."""
from __future__ import annotations
import glob
from pathlib import Path
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
GAIA_DR4_JYEAR = 2017.5       # gaiadr4.gaia_source ref_epoch
CATWISE_JYEAR = 2015.4        # CatWISE2020 ra/dec at MJD 57170
MAS_PER_ARCSEC = 1000.0


def pm_arcsec_yr_to_mas_yr(pm_arcsec_yr):
    return np.asarray(pm_arcsec_yr) * MAS_PER_ARCSEC


def move_deg(ra_deg, dec_deg, pmra_mas_yr, pmdec_mas_yr, from_jyear, to_jyear):
    """Linear proper-motion propagation (pmra includes cos dec). Fine for <~20 yr."""
    dt_yr = np.asarray(to_jyear) - np.asarray(from_jyear)
    dec = np.asarray(dec_deg, float)
    ddec_deg = np.asarray(pmdec_mas_yr) * dt_yr / 3.6e6
    dra_deg = np.asarray(pmra_mas_yr) * dt_yr / 3.6e6 / np.cos(np.radians(dec))
    return np.asarray(ra_deg) + dra_deg, dec + ddec_deg


def load_gaia(kind: str) -> pd.DataFrame:
    fs = sorted(glob.glob(str(REPO / f"data/raw/companions/gaia/{kind}_*.parquet")))
    return pd.concat([pd.read_parquet(f) for f in fs], ignore_index=True)


def load_hosts() -> pd.DataFrame:
    return load_gaia("hosts")
