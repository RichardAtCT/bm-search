"""Step 6: candidate companions = passing pairs whose companion is not in the truth list.
Flags known UltracoolSheet objects, merges channel A/B detections of one object, attaches the
control-based purity for the pair's separation and latitude bin, and writes
data/derived/companions/candidates.csv. Unlisted objects are candidate companions only."""
import numpy as np, pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from comp_common import REPO, move_deg, GAIA_DR4_JYEAR, CATWISE_JYEAR

d = REPO / "data/derived/companions"
SEP_BINS = [0, 30, 60, 120, 300]; B_BINS = [0, 10, 20, 30, 90]


def near(ra, dec, ra2, dec2, r_arcsec):
    if len(ra2) == 0 or len(ra) == 0:
        return np.zeros(len(ra), bool), np.full(len(ra), -1)
    i, d2, _ = SkyCoord(ra, dec, unit="deg").match_to_catalog_sky(SkyCoord(ra2, dec2, unit="deg"))
    return d2.arcsec < r_arcsec, i


def main():
    A = pd.read_parquet(d / "pairs_A.parquet"); A = A[A.pass_all | A.pass_ext].copy()
    A["list"] = np.where(A.pass_all, "A", "A_ext")
    A["ra2017"], A["dec2017"] = move_deg(A.ra, A.dec, A.pmra_mas_yr, A.pmdec_mas_yr, CATWISE_JYEAR, GAIA_DR4_JYEAR)
    B = pd.read_parquet(d / "pairs_B.parquet"); B = B[B.pass_all].copy(); B["list"] = "B"
    B["ra2017"], B["dec2017"] = B.ra, B.dec
    # truth (all splits, tied or not) and every UltracoolSheet object, moved to 2017.5
    t = pd.read_csv(d / "truth_pairs.csv")
    tra, tdec = move_deg(t.ra_deg, t.dec_deg, t.pmra_mas_yr.fillna(0), t.pmdec_mas_yr.fillna(0), t.epoch_jyear, GAIA_DR4_JYEAR)
    u_ = pd.read_csv(REPO / "data/raw/refs/ultracoolsheet_v2.1.0_main.csv", low_memory=False)
    ura, udec = move_deg(u_.ra_j2000_formula, u_.dec_j2000_formula, u_.pmra_formula.fillna(0), u_.pmdec_formula.fillna(0), 2000.0, GAIA_DR4_JYEAR)
    rows = []
    for X in (A, B):
        X["in_truth"], _ = near(X.ra2017.values, X.dec2017.values, np.asarray(tra), np.asarray(tdec), 5)
        m, i = near(X.ra2017.values, X.dec2017.values, np.asarray(ura), np.asarray(udec), 5)
        X["ucs_name"] = np.where(m, u_.name.values[i], "")
        X["ucs_spt"] = np.where(m, u_.spt_opt.fillna(u_.spt_ir).astype(str).values[i], "")
        rows.append(X)
    # one object found by both channels -> keep the A row, mark also_B
    mAB, _ = near(A.ra2017.values, A.dec2017.values, B.ra2017.values, B.dec2017.values, 3)
    A["also_B"] = mAB
    mBA, _ = near(B.ra2017.values, B.dec2017.values, A.ra2017.values, A.dec2017.values, 3)
    B = B[~mBA].copy(); B["also_B"] = True
    keep = ["list", "also_B", "host_source_id", "host_plx_mas", "host_g", "sep_arcsec", "sep_au", "ra", "dec",
            "ra2017", "dec2017", "pmra_mas_yr", "pmdec_mas_yr", "host_pmra_mas_yr", "host_pmdec_mas_yr",
            "in_truth", "ucs_name", "ucs_spt"]
    c = pd.concat([A[keep + ["source_name", "w1mpro", "w2mpro", "w1w2", "M_W2", "pm_snr", "pmz", "gaia_g", "M_G", "host_abs_b_deg", "nb", "cc_flags"]],
                   B[keep + ["gaia_source_id", "g", "bp_rp", "M_G", "plx_mas", "plx_err_mas", "ruwe"]]], ignore_index=True)
    c["host_abs_b_deg"] = c.host_abs_b_deg.fillna(pd.Series(np.abs(SkyCoord(c.ra.values, c.dec.values, unit="deg").galactic.b.deg)))
    # purity from the shifted-host control
    r = pd.read_csv(d / "chance_rates.csv")
    c["sep_bin"] = pd.cut(c.sep_arcsec, SEP_BINS).astype(str); c["b_bin"] = pd.cut(c.host_abs_b_deg, B_BINS).astype(str)
    c["rate_list"] = np.where(c.list == "A_ext", "pass_ext", "pass_all"); c["rate_ch"] = np.where(c.list == "B", "B", "A")
    rs = r.groupby(["channel", "list", "sep_bin"])[["pairs", "control"]].sum().reset_index()
    rs["purity_sep"] = (1 - rs.control / rs.pairs).clip(lower=0)
    c = c.merge(rs[["channel", "list", "sep_bin", "purity_sep"]].rename(columns={"channel": "rate_ch", "list": "rate_list"}),
                on=["rate_ch", "rate_list", "sep_bin"], how="left")
    c["n_on_host"] = c.groupby("host_source_id").host_source_id.transform("size")
    c["status"] = np.where(c.in_truth, "known companion", np.where(c.ucs_name != "", "known ultracool (not listed as companion)", "candidate companion"))
    c = c.drop(columns=["rate_list", "rate_ch"]).sort_values(["status", "purity_sep"], ascending=[True, False])
    c.to_csv(d / "candidates_all.csv", index=False)
    print(c.groupby(["status", "list"]).size())
    cc = c[c.status == "candidate companion"]
    print("candidates by sep bin:\n", cc.groupby(["list", "sep_bin"]).size())
    print("expected real (sum purity):", round(cc.purity_sep.sum()), "hosts with >=3 candidates:", (cc.groupby("host_source_id").size() >= 3).sum())


if __name__ == "__main__":
    main()
