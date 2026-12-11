"""Step 8: metrics.json, plots and report.md for one field.

Recovery is measured against known L/T/Y dwarfs inside the field AND inside the
stated limits (W2 <= w2_max, motion >= pm_min); the raw count against all known
objects in the field is reported too.
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

import common as C
from vet import FP_LABELS


def binned_recovery(known: pd.DataFrame, col: str, edges) -> pd.DataFrame:
    k = known[np.isfinite(known[col].astype(float))]
    b = pd.cut(k[col].astype(float), edges)
    g = k.groupby(b, observed=False)["recovered"]
    return pd.DataFrame({"n": g.size(), "recovered": g.sum()}).reset_index()


def wilson(k: int, n: int, z: float = 1.0) -> tuple[float, float]:
    """68% Wilson interval for a binomial fraction."""
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (c - h, c + h)


def plot_recovery(known: pd.DataFrame, col: str, edges, xlabel: str, path, limit=None, logx=False):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(5.5, 3.6))
    for subset, lab, mk in ((known, "all known in field", "o"), (known[known["inside_limits"]], "inside limits", "s")):
        t = binned_recovery(subset, col, edges)
        x = np.array([iv.mid for iv in t[col]])
        f = np.where(t["n"] > 0, t["recovered"] / t["n"].clip(lower=1), np.nan)
        lo_hi = np.array([wilson(int(r), int(n)) for r, n in zip(t["recovered"], t["n"])])
        # clip: at f = 0 or 1 the Wilson bound can sit a rounding error on the wrong side
        yerr = np.clip([f - lo_hi[:, 0], lo_hi[:, 1] - f], 0, None)
        ax.errorbar(x, f, yerr=yerr, fmt=mk + "-", ms=4, capsize=2, label=lab)
    if limit is not None:
        ax.axvline(limit, color="0.5", ls=":", lw=1)
    if logx:
        ax.set_xscale("log")
    ax.set_ylim(-0.03, 1.05)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("fraction recovered")
    ax.legend(fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def plot_rpm(cuts_df: pd.DataFrame, surv: pd.DataFrame, cfg: dict, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(5.5, 4.5))
    bg = cuts_df[np.isfinite(cuts_df["h_w2"]) & np.isfinite(cuts_df["w1w2"])]
    ax.scatter(bg["w1w2"], bg["h_w2"], s=2, c="0.75", lw=0, label="pre-filtered CatWISE", rasterized=True)
    for lab, col, mk in (("known", "tab:blue", "o"), ("unknown", "tab:orange", "*")):
        s = surv[surv["label"] == lab]
        ax.scatter(s["w1w2"], s["h_w2"], s=18 if mk == "o" else 40, c=col, marker=mk, label=f"survivor, {lab}")
    ax.axvline(cfg["cuts"]["w1w2_min"], color="0.4", ls=":", lw=1)
    ax.invert_yaxis()
    ax.set_xlabel("W1 - W2 (mag)")
    ax.set_ylabel(r"$H_{W2}$ = W2 + 5 log$_{10}\mu$ + 5")
    ax.legend(fontsize=7, frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def main() -> None:
    args = C.field_arg_parser(__doc__.splitlines()[0]).parse_args()
    cfg = C.load_pipeline_config()
    field = C.get_field(args.field)
    C.guard_test_field(field)
    d, o = C.derived_dir(field["name"]), C.out_dir(field["name"])
    known = pd.read_parquet(d / "known.parquet")
    surv = pd.read_parquet(d / "survivors_labelled.parquet")
    cuts_df = pd.read_parquet(d / "cuts.parquet")
    notes = pd.read_csv(o / "vet_notes.csv", dtype={"eye_label": str}, keep_default_na=False) \
        if (o / "vet_notes.csv").exists() else pd.DataFrame(columns=["auto_label", "eye_label"])
    area = C.cap_area_deg2(field["radius_deg"])

    inl = known["inside_limits"].astype(bool)
    n_in, n_rec_in = int(inl.sum()), int((known["recovered"] & inl).sum())
    final_label = np.where(notes["eye_label"].astype(str).str.len() > 0, notes["eye_label"], notes["auto_label"]) \
        if len(notes) else np.array([])
    n_fp = int(np.isin(final_label, list(FP_LABELS)).sum())
    n_leads = int((final_label == "lead").sum())
    n_unknown = int((surv["label"] == "unknown").sum())
    rec_frac = n_rec_in / n_in if n_in else None
    target = cfg.get("success", {}).get("recovery_min", 0.8)
    metrics = {
        "field": field["name"], "role": field["role"],
        "centre_ra_deg": field["ra_deg"], "centre_dec_deg": field["dec_deg"],
        "radius_deg": field["radius_deg"], "area_deg2": round(area, 3),
        "git_hash": C.git_hash(),
        "cuts": cfg["cuts"],
        "n_prefiltered": int(len(cuts_df)),
        "n_survivors": int(len(surv)),
        "n_survivors_known": int((surv["label"] == "known").sum()),
        "n_survivors_unknown": n_unknown,
        "n_known_in_field": int(len(known)),
        "n_known_inside_limits": n_in,
        "n_recovered_inside_limits": n_rec_in,
        "n_recovered_all": int(known["recovered"].sum()),
        "recovery_inside_limits": rec_frac,
        "recovery_inside_limits_68ci": list(wilson(n_rec_in, n_in)) if n_in else None,
        "recovery_target": target,
        "recovery_pass": (rec_frac >= target) if rec_frac is not None else None,
        "n_false_positives_labelled": n_fp,
        "false_positives_per_deg2": n_fp / area,
        "unknown_survivors_per_deg2_upper_bound": n_unknown / area,
        "false_positive_labels": pd.Series(final_label).value_counts().to_dict() if len(final_label) else {},
        "labels_from_eye_check": int((notes["eye_label"].astype(str).str.len() > 0).sum()) if len(notes) else 0,
        "n_unlisted_leads": n_leads,
        "miss_reasons_inside_limits": known.loc[inl & ~known["recovered"], "miss_reason"].value_counts().to_dict(),
    }
    (o / "metrics.json").write_text(json.dumps(metrics, indent=2, default=float))

    cuts = cfg["cuts"]
    plot_recovery(known, "limit_w2_mag", np.arange(8, 18.5, 0.5), "W2 (mag)", o / "recovery_by_w2.png", cuts["w2_max"])
    plot_recovery(known, "limit_pm_arcsec_yr", np.geomspace(0.02, 5, 14), r"total motion $\mu$ (arcsec/yr)",
                  o / "recovery_by_pm.png", cuts["pm_min_arcsec_yr"], logx=True)
    plot_rpm(cuts_df, surv, cfg, o / "rpm_diagram.png")

    misses_in = known[inl & ~known["recovered"]]
    leads = notes[np.isin(final_label, ["lead", "check"])].assign(final=final_label[np.isin(final_label, ["lead", "check"])]) \
        if len(notes) else notes
    lines = [
        f"# Field `{field['name']}` ({field['role']})", "",
        f"Centre RA {field['ra_deg']}, Dec {field['dec_deg']}, radius {field['radius_deg']} deg "
        f"({area:.1f} deg²). Code version `{metrics['git_hash'][:10]}`.", "",
        "## Recovery", "",
        f"- Known L/T/Y dwarfs in field: **{len(known)}**; inside the limits (W2 ≤ {cuts['w2_max']}, "
        f"μ ≥ {cuts['pm_min_arcsec_yr']}″/yr): **{n_in}**.",
        f"- Recovered inside limits: **{n_rec_in}/{n_in}**" +
        (f" = **{100 * rec_frac:.0f}%** (68% interval {100 * metrics['recovery_inside_limits_68ci'][0]:.0f}–"
         f"{100 * metrics['recovery_inside_limits_68ci'][1]:.0f}%; target {100 * target:.0f}%)." if n_in else "."),
        f"- Recovered of all known in field (raw): {metrics['n_recovered_all']}/{len(known)}.", "",
        "![recovery vs W2](recovery_by_w2.png) ![recovery vs motion](recovery_by_pm.png)", "",
        "## Survivors and false positives", "",
        f"- Pre-filtered CatWISE sources: {len(cuts_df)}; survivors of all cuts: {len(surv)} "
        f"({metrics['n_survivors_known']} known, {n_unknown} not in the reference lists).",
        f"- Labelled false positives: {n_fp} = **{metrics['false_positives_per_deg2']:.3f} per deg²** "
        f"(upper bound if every unknown is false: {metrics['unknown_survivors_per_deg2_upper_bound']:.3f} per deg²).",
        f"- Labels: {metrics['false_positive_labels']} ({metrics['labels_from_eye_check']} confirmed by eye; the rest are automatic proposals).",
        "", "![reduced proper motion diagram](rpm_diagram.png)", "",
        "## Misses inside the limits", "",
    ]
    if len(misses_in):
        lines += ["| object | SpT | W2 | μ (″/yr) | reason |", "|---|---|---|---|---|"]
        for _, r in misses_in.iterrows():
            lines.append(f"| {r['ref_name']} | {r['spt']} | {r['limit_w2_mag']:.2f} | {r['limit_pm_arcsec_yr']:.3f} | {r['miss_reason']} |")
    else:
        lines.append("None.")
    lines += ["", "Full list including objects outside the limits: `misses.csv`.", "",
              "## Unlisted candidates (leads, not discoveries)", ""]
    if len(leads):
        lines += ["Label `lead`: nothing in the reference lists, SIMBAD or Gaia. Label `check`: ambiguous "
                  "(for example a SIMBAD high-motion star with no spectral type). Both need the eye check.", "",
                  "| rank | label | CatWISE name | W2 | W1−W2 | μ (″/yr) | H_W2 | note |", "|---|---|---|---|---|---|---|---|"]
        for _, r in leads.iterrows():
            lines.append(f"| {r['rank']} | {r['final']} | {r['source_name']} | {float(r['w2mpro']):.2f} | {float(r['w1w2']):.2f} | "
                         f"{float(r['pm_arcsec_yr']):.3f} | {float(r['h_w2']):.2f} | {r['note']} |")
    else:
        lines.append("None passed every cut without a reference-list or SIMBAD counterpart. "
                     "That is a valid result: the limits above say what the search could have found.")
    (o / "report.md").write_text("\n".join(lines) + "\n")
    print(json.dumps({k: metrics[k] for k in ("n_known_inside_limits", "n_recovered_inside_limits",
                                               "recovery_inside_limits", "false_positives_per_deg2",
                                               "n_unlisted_leads")}, default=float))


if __name__ == "__main__":
    main()
