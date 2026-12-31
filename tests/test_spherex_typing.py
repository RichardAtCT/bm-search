"""Offline checks for the SPHEREx extraction and typing maths."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src" / "spherex"))
RAW = Path(__file__).resolve().parents[1] / "data/raw/spherex"
pytestmark = pytest.mark.skipif(not (RAW / "spiff/spherex_bins.csv").exists(), reason="needs the fetched SPHEREx data")


def test_surface_brightness_to_microjy():
    # 1 MJy/sr over 1 arcsec^2 = 1e12 uJy * (pi/648000)^2
    want = 1e12 * (np.pi / 648000) ** 2
    from photometry import UJY_PER_MJYSR_ARCSEC2
    assert UJY_PER_MJYSR_ARCSEC2 == pytest.approx(want, rel=1e-6)


def test_type_names():
    from typing_fit import type_name
    assert [type_name(v) for v in (6, 9.5, 10, 13.2, 20)] == ["M6", "M9.5", "L0", "L3", "T0"]


def test_fit_recovers_scaled_template():
    from typing_fit import BINS, fit_own
    g = np.arange(6, 17.1, 0.25)
    T = np.array([np.exp((x - 10) * 0.05 * (BINS - 2.5)) for x in g])
    Z = dict(grid=g, T=T, spread=np.full(len(BINS), 0.03))
    f = 500 * T[30]
    r = fit_own(f, 0.05 * f, Z)
    assert abs(r["mean"] - g[30]) < 0.3 and r["scale"] == pytest.approx(500, rel=0.02)
