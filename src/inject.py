"""Stretch goal: catalogue-level fake-object tests (completeness of the cuts).

Fake sources get true W2, motion and W1-W2; observed values add noise drawn from
the real CatWISE uncertainties at that W2 (median per 0.5 mag bin of the field's
pre-filtered sources). They go through the same apply_cuts() as real data, with
clean flags and no Gaia match.

Caveat (SPEC): this tests the cuts only, not whether CatWISE would have detected
and measured the source. That needs injections into the unWISE images.

Outputs: out/<field>/completeness.csv, completeness.png
"""
from __future__ import annotations

import numpy as np
import pandas as pd

import common as C
from select_candidates import apply_cuts


def noise_model(cuts_df: pd.DataFrame, w2_bins) -> pd.DataFrame:
    df = cuts_df[np.isfinite(cuts_df["w2mpro"])].copy()
    df["bin"] = pd.cut(df["w2mpro"], w2_bins)
    g = df.groupby("bin", observed=False)
    m = pd.DataFrame({
        "sig_pm_comp_arcsec_yr": g.apply(lambda x: np.nanmedian(np.r_[x["sig_pmra_arcsec_yr"], x["sig_pmdec_arcsec_yr"]])
                                         if len(x) else np.nan, include_groups=False),
        "w1sig": g["w1sigmpro"].median(), "w2sig": g["w2sigmpro"].median(), "n": g.size(),
    }).reset_index()
    return m.ffill().bfill()


def make_fakes(cfg: dict, model: pd.DataFrame, rng) -> pd.DataFrame:
    ic = cfg["inject"]
    w2e, pme = np.array(ic["w2_edges"]), np.array(ic["pm_edges_arcsec_yr"])
    rows = []
    for i in range(len(w2e) - 1):
        for j in range(len(pme) - 1):
            n = ic["n_per_cell"]
            w2 = rng.uniform(w2e[i], w2e[i + 1], n)
            mu = np.exp(rng.uniform(np.log(pme[j]), np.log(pme[j + 1]), n))
            pa = rng.uniform(0, 2 * np.pi, n)
            col = rng.uniform(*ic["w1w2_range"], n)
            m = model.iloc[min(i, len(model) - 1)]
            s_pm, s1, s2 = m["sig_pm_comp_arcsec_yr"], m["w1sig"], m["w2sig"]
            rows.append(pd.DataFrame({
                "true_w2": w2, "true_pm_arcsec_yr": mu, "true_w1w2": col,
                "w2mpro": w2 + rng.normal(0, s2, n), "w1mpro": w2 + col + rng.normal(0, s1, n),
                "pmra_arcsec_yr": mu * np.sin(pa) + rng.normal(0, s_pm, n),
                "pmdec_arcsec_yr": mu * np.cos(pa) + rng.normal(0, s_pm, n),
                "sig_pmra_arcsec_yr": s_pm, "sig_pmdec_arcsec_yr": s_pm,
                "w1sigmpro": s1, "w2sigmpro": s2, "w2snr": 1.0857 / s2,
                "ab_flags": cfg["cuts"]["ab_flags_clean"], "cc_flags": cfg["cuts"]["cc_flags_clean"],
                "nb": 1, "na": 0, "gaia_match": False, "gaia_pm_mismatch": False,
                "gaia_g": np.nan, "gaia_rp": np.nan, "gaia_plx_mas": np.nan, "gaia_plx_err_mas": np.nan,
                "w2_bin": i, "pm_bin": j,
            }))
    return pd.concat(rows, ignore_index=True)


def main() -> None:
    args = C.field_arg_parser(__doc__.splitlines()[0]).parse_args()
    cfg = C.load_pipeline_config()
    field = C.get_field(args.field)
    C.guard_test_field(field)
    d, o = C.derived_dir(field["name"]), C.out_dir(field["name"])
    cuts_df = pd.read_parquet(d / "cuts.parquet")
    ic = cfg["inject"]
    model = noise_model(cuts_df, ic["w2_edges"])
    fakes = apply_cuts(make_fakes(cfg, model, np.random.default_rng(ic["seed"])), cfg["cuts"])
    comp = fakes.groupby(["w2_bin", "pm_bin"])["survivor"].mean().unstack()
    w2e, pme = ic["w2_edges"], ic["pm_edges_arcsec_yr"]
    tidy = comp.stack().rename("completeness").reset_index()
    tidy["w2_lo"] = [w2e[i] for i in tidy["w2_bin"]]
    tidy["w2_hi"] = [w2e[i + 1] for i in tidy["w2_bin"]]
    tidy["pm_lo_arcsec_yr"] = [pme[j] for j in tidy["pm_bin"]]
    tidy["pm_hi_arcsec_yr"] = [pme[j + 1] for j in tidy["pm_bin"]]
    C.write_csv(tidy.drop(columns=["w2_bin", "pm_bin"]), o / "completeness.csv")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6, 4.2))
    mesh = ax.pcolormesh(pme, w2e, comp.to_numpy(), vmin=0, vmax=1, cmap="viridis")
    ax.set_xscale("log")
    ax.set_xlabel(r"true motion $\mu$ (arcsec/yr)")
    ax.set_ylabel("true W2 (mag)")
    ax.invert_yaxis()
    fig.colorbar(mesh, label="fraction passing cuts")
    ax.set_title("Catalogue-level injection: completeness of the cuts", fontsize=9)
    fig.tight_layout()
    fig.savefig(o / "completeness.png", dpi=130)
    plt.close(fig)
    print(f"{len(fakes)} fakes, overall pass fraction {fakes['survivor'].mean():.2f}")


if __name__ == "__main__":
    main()
