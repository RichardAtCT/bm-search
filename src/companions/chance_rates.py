"""Chance-pair rates from the shifted-host control, per channel, separation bin and |b| bin.
Writes data/derived/companions/chance_rates.csv (n_pairs, n_control, purity = 1 - control/pairs)."""
import numpy as np, pandas as pd
from astropy.coordinates import SkyCoord
from comp_common import REPO

SEP_BINS = [0, 30, 60, 120, 300]
B_BINS = [0, 10, 20, 30, 90]


def tab(kind, ch):
    d = REPO / "data/derived/companions"
    x = pd.read_parquet(d / f"{kind}_{ch}.parquet")
    rows = []
    for lst in (["pass_all", "pass_ext"] if ch == "A" else ["pass_all"]):
        y = x[x[lst]].copy()
        if "host_abs_b_deg" not in y:
            y["host_abs_b_deg"] = np.abs(SkyCoord(y.ra.values, y.dec.values, unit="deg").galactic.b.deg)
        y["sep_bin"] = pd.cut(y.sep_arcsec, SEP_BINS).astype(str)
        y["b_bin"] = pd.cut(y.host_abs_b_deg, B_BINS).astype(str)
        g = y.groupby(["sep_bin", "b_bin"]).size().rename(kind).reset_index()
        g["channel"] = ch; g["list"] = lst
        rows.append(g)
    return pd.concat(rows)


def main():
    out = []
    for ch in "AB":
        p, c = tab("pairs", ch), tab("control", ch)
        m = p.merge(c, on=["channel", "list", "sep_bin", "b_bin"], how="outer").fillna(0)
        out.append(m)
    m = pd.concat(out)
    m["purity"] = (1 - m.control / m.pairs.replace(0, np.nan)).clip(lower=0)
    m.to_csv(REPO / "data/derived/companions/chance_rates.csv", index=False)
    s = m.groupby(["channel", "list", "sep_bin"])[["pairs", "control"]].sum()
    s["purity"] = (1 - s.control / s.pairs).clip(lower=0).round(2)
    print(s.to_string())


if __name__ == "__main__":
    main()
