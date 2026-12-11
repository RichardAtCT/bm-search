"""Step 5: score channels A and B against the truth list (one split at a time) and say why each miss was lost.

--split tune   : tuning half (look as often as needed)
--split heldout: ONLY after prereg/companions.md is frozen (refuses otherwise)
"""
from __future__ import annotations
import argparse, sys
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from comp_common import REPO, move_deg, GAIA_DR4_JYEAR, CATWISE_JYEAR

MATCH_ARCSEC = 5.0  # literature positions/motions of faint companions are often off by a few arcsec
CUT_ORDER_A = ["c_lat", "c_notself", "c_sep", "c_w2", "c_snr", "c_pmz", "c_ucd", "c_cmd", "c_notstar"]
CUT_ORDER_B = ["c_sep", "c_ucd", "c_plx", "c_ruwe", "c_colour"]


def frozen() -> bool:
    """Frozen = prereg says so AND every listed file still has its recorded sha256."""
    import hashlib, re
    p = REPO / "prereg/companions.md"
    if not p.exists() or "STATUS: FROZEN" not in p.read_text():
        return False
    for f, h in re.findall(r"^(src/companions/\S+\.py) sha256: ([0-9a-f]{64})", p.read_text(), re.M):
        if hashlib.sha256((REPO / f).read_bytes()).hexdigest() != h:
            sys.exit(f"{f} changed since the freeze: log it in CHANGELOG.md and re-freeze before held-out scoring")
    return True


def match(t, rows, jyear, done_pixels=None):
    """For each truth row, nearest row of the same host within MATCH_ARCSEC (moved to jyear)."""
    ra, dec = move_deg(t.ra_deg, t.dec_deg, t.pmra_mas_yr.fillna(0), t.pmdec_mas_yr.fillna(0), t.epoch_jyear, jyear)
    res = []
    g = rows.groupby("host_source_id")
    for i, (hsid, r, d) in enumerate(zip(t.host_source_id, ra, dec)):
        if pd.isna(hsid) or int(hsid) not in g.groups:
            res.append(None); continue
        rr = g.get_group(int(hsid))
        sep = SkyCoord(r, d, unit="deg").separation(SkyCoord(rr.ra.values, rr.dec.values, unit="deg")).arcsec
        k = np.argmin(sep)
        res.append(rr.iloc[k] if sep[k] < MATCH_ARCSEC else None)
    return res


def why(row, order):
    if row is None:
        return "no motion-matched row"
    if row.pass_all:
        return ""
    return ";".join(c for c in order if not row[c])


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--split", required=True, choices=["tune", "heldout", "all"])
    a = ap.parse_args()
    if a.split != "tune" and not frozen():
        sys.exit("prereg/companions.md is not frozen: held-out scoring refused")
    t = pd.read_csv(REPO / "data/derived/companions/truth_pairs.csv", dtype={"host_source_id": "Int64"})
    t = t[t.split != "nohost"] if a.split == "all" else t[t.split == a.split]
    d = REPO / "data/derived/companions"
    A = pd.read_parquet(d / "pairs_A.parquet"); B = pd.read_parquet(d / "pairs_B.parquet")
    mA, mB = match(t, A, CATWISE_JYEAR), match(t, B, GAIA_DR4_JYEAR)
    t = t.copy()
    t["found_A"] = [r is not None and bool(r.pass_all) for r in mA]
    t["found_B"] = [r is not None and bool(r.pass_all) for r in mB]
    t["found_A_ext"] = [r is not None and bool(r.pass_ext) for r in mA]
    t["why_A"] = [why(r, CUT_ORDER_A) for r in mA]
    t["why_B"] = [why(r, CUT_ORDER_B) for r in mB]
    t["cw_w2"] = [r.w2mpro if r is not None else np.nan for r in mA]
    t["cw_w1w2"] = [r.w1w2 if r is not None else np.nan for r in mA]
    t["cw_M_W2"] = [r.M_W2 if r is not None else np.nan for r in mA]
    t["cw_pm_snr"] = [r.pm_snr if r is not None else np.nan for r in mA]
    t["gaia_M_G"] = [r.M_G if r is not None else np.nan for r in mB]
    t["found"] = t.found_A | t.found_B
    hpm = t.host_pm_mas_yr >= 100
    late = t.sptnum.isna() | (t.sptnum >= 8)  # M8 and later (or untyped) is the yardstick
    wide = (t.sep_arcsec > 300) | (t.sep_au > 10000)
    t["scope"] = np.where(t.sep_arcsec < 5, "sep<5\"", np.where(wide, "sep>300\" or >10,000 au",
                 np.where(~late, "earlier than M8", np.where(~hpm, "host pm<100", "in"))))
    out = d / f"score_{a.split}.csv"; t.to_csv(out, index=False)
    print(t.groupby("scope").agg(n=("found", "size"), found=("found", "sum"), A=("found_A", "sum"), B=("found_B", "sum"),
                                 A_ext_extra=("found_A_ext", "sum")))
    print(t[t.scope == "in"].why_A.value_counts().head(12))


if __name__ == "__main__":
    main()
