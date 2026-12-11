"""Running summary of the v4 survey (frozen v4 over config/fields_survey.yaml fields).

Pools every finished survey field: recovery of known L/T/Y inside the limits (overall and
by W2), miss reasons, unknowns per deg2, lead verdicts from tools/vet_survey_leads.py, and
one table of all candidate / strong candidate leads. Re-run any time; it only reads outputs.

Writes out/v4_survey/{summary.md, candidates.csv, fields.csv, recovery_by_w2.png}.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.stats import beta

OUT = Path("out/v4_survey")


def ci(k, n, q=0.68):
    if n == 0:
        return (np.nan, np.nan)
    a = (1 - q) / 2
    lo = beta.ppf(a, k, n - k + 1) if k > 0 else 0.0
    hi = beta.ppf(1 - a, k + 1, n - k) if k < n else 1.0
    return lo, hi


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    fields = yaml.safe_load(open("config/fields_survey.yaml"))["fields"]
    names = [n for n in fields if n.startswith("s")]
    rows, known, leads = [], [], []
    for n in names:
        m = Path(f"out/{n}/metrics.json")
        lv = Path(f"out/{n}/leads_vetted.csv")
        if not (m.exists() and lv.exists()):
            continue
        k = pd.read_parquet(f"data/derived/{n}/known.parquet").assign(field=n)
        k = k[k.inside_limits]
        known.append(k)
        mj = json.load(open(m))
        v = pd.read_csv(f"out/{n}/vet_notes.csv")
        L = pd.read_csv(lv).assign(field=n)
        leads.append(L)
        f = fields[n]
        rows.append({"field": n, "ra_deg": f["ra_deg"], "dec_deg": f["dec_deg"], "area_deg2": mj.get("area_deg2", 100.0),
                     "known_inside": len(k), "recovered": int(k.recovered.sum()),
                     "unknowns": int((v.auto_label != "known").sum()) if "auto_label" in v else np.nan,
                     "leads": int((v.auto_label == "lead").sum()),
                     "candidates": int(L.verdict.isin(["candidate", "strong candidate"]).sum()) if len(L) else 0,
                     "strong": int((L.verdict == "strong candidate").sum()) if len(L) else 0})
    if not rows:
        print("no finished survey fields yet")
        return
    F = pd.DataFrame(rows)
    F.to_csv(OUT / "fields.csv", index=False)
    K = pd.concat(known, ignore_index=True)
    Ld = pd.concat(leads, ignore_index=True)
    cand = Ld[Ld.verdict.isin(["candidate", "strong candidate"])].copy()
    cand["plx_snr"] = cand.gaia_plx_mas / cand.gaia_plx_err_mas
    cand["dist_pc"] = np.where(cand.plx_snr >= 5, 1000 / cand.gaia_plx_mas, np.nan)
    cols = ["field", "source_name", "verdict", "w2mpro", "w1w2", "pm_arcsec_yr", "j_minus_w2", "j_minus_k", "ps_i_minus_z",
            "gaia_g", "gaia_plx_mas", "gaia_plx_err_mas", "dist_pc", "novelty", "tmass_track_resid_arcsec",
            "ps_track_resid_arcsec", "ra_deg", "dec_deg"]
    cand = cand.sort_values(["verdict", "dist_pc", "j_minus_w2"], ascending=[False, True, False])
    cand[cols].to_csv(OUT / "candidates.csv", index=False)

    nk, nr = len(K), int(K.recovered.sum())
    lo, hi = ci(nr, nk)
    bins = [8, 13, 14, 14.5, 15, 15.5]
    K["w2bin"] = pd.cut(K.ref_w2_mag, bins)
    byw = K.groupby("w2bin", observed=False).recovered.agg(["sum", "count"])
    reasons = K[~K.recovered].miss_reason.fillna("unknown").str.split(r"[ (:;]").str[0:3].str.join(" ")
    area = F.area_deg2.sum()

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        x = [b.mid for b in byw.index]
        frac = byw["sum"] / byw["count"].replace(0, np.nan)
        err = np.array([ci(int(s), int(c)) for s, c in zip(byw["sum"], byw["count"])]).T
        fig, ax = plt.subplots(figsize=(6, 4))
        ax.errorbar(x, frac, yerr=[frac - err[0], err[1] - frac], fmt="o-")
        for xi, (s, c) in zip(x, zip(byw["sum"], byw["count"])):
            ax.annotate(f"{s}/{c}", (xi, 0.05), ha="center", fontsize=8)
        ax.set_ylim(0, 1.05)
        ax.set_xlabel("W2 (reference list)")
        ax.set_ylabel("fraction recovered")
        ax.set_title(f"Frozen v4 survey: {len(F)} fields, {nr}/{nk} known recovered")
        fig.tight_layout()
        fig.savefig(OUT / "recovery_by_w2.png", dpi=120)
    except Exception as e:
        print("plot failed:", e)

    md = [f"# v4 survey: frozen v4 over fresh sky (running summary)", "",
          f"Fields finished: {len(F)} of 80 ({area:.0f} deg2). Code: frozen v4 (e9f6a73), unchanged. "
          "Leads are follow-up targets, not discoveries.", "",
          "## Known L/T/Y dwarfs inside the limits", "",
          f"Recovered {nr}/{nk} = {nr / nk:.0%} (68% interval {lo:.0%}-{hi:.0%}).", "",
          "| W2 | recovered |", "|---|---|"]
    md += [f"| {b} | {int(s)}/{int(c)} |" for b, (s, c) in byw.iterrows()]
    md += ["", "Miss reasons:", ""] + [f"- {r}: {c}" for r, c in reasons.value_counts().items()]
    md += ["", "## Unknowns and leads", "",
           f"Unknowns {int(F.unknowns.sum())} ({F.unknowns.sum() / area:.2f} per deg2); leads {int(F.leads.sum())}.", "",
           "Lead verdicts (automatic vetting chain, tools/vet_survey_leads.py):", ""]
    md += [f"- {k}: {v}" for k, v in Ld.verdict.value_counts().items()]
    md += ["", f"## Candidates ({len(cand)}; strong {int((cand.verdict == 'strong candidate').sum())})", "",
           "Red, point-like, on the CatWISE motion track in 2MASS or Pan-STARRS; strong = also Gaia DR4 "
           "parallax S/N >= 5 or Gaia motion agrees. All need a spectrum.", "",
           "| field | lead | verdict | W2 | J-W2 | i-z | Gaia plx (mas) | dist (pc) | novelty |", "|---|---|---|---|---|---|---|---|---|"]
    for _, c in cand.iterrows():
        f2 = lambda x, p=2: "" if pd.isna(x) else f"{x:.{p}f}"
        md.append(f"| {c.field} | {c.source_name} | {c.verdict} | {f2(c.w2mpro)} | {f2(c.j_minus_w2)} | {f2(c.ps_i_minus_z)} | "
                  f"{f2(c.gaia_plx_mas, 1)} | {f2(c.dist_pc, 0)} | {c.novelty} |")
    md += ["", "## Per field", "", "| " + " | ".join(F.columns) + " |", "|" + "---|" * len(F.columns)]
    md += ["| " + " | ".join(str(x) for x in r) + " |" for r in F.itertuples(index=False)]
    (OUT / "summary.md").write_text("\n".join(md) + "\n")
    print("\n".join(md[:12]))


if __name__ == "__main__":
    main()
