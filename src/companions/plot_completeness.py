"""Held-out completeness of the frozen search, by separation, W2 and spectral class (68% intervals)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import beta
from comp_common import REPO

def ci(k, n):
    return (beta.ppf(0.16, k, n - k + 1) if k > 0 else 0.0, beta.ppf(0.84, k + 1, n - k) if k < n else 1.0)

t = pd.read_csv(REPO / "data/derived/companions/score_heldout.csv"); i = t[t.scope == "in"].copy()
i["sep"] = pd.cut(i.sep_arcsec, [5, 30, 60, 120, 300], labels=["5-30\"", "30-60\"", "60-120\"", "120-300\""])
i["w2"] = pd.cut(i.w2_lit.fillna(i.cw_w2), [0, 13, 14, 15, 16.5], labels=["<13", "13-14", "14-15", "15-16.5"])
i["cls"] = pd.Categorical(np.where(i.sptnum >= 20, "T/Y", np.where(i.sptnum >= 10, "L", "M8-M9")), ["M8-M9", "L", "T/Y"])
fig, axs = plt.subplots(1, 3, figsize=(11, 3.6), sharey=True)
ink, mark, grid = "#2b2b2b", "#2a6fdb", "#e3e3e3"
for ax, (col, title) in zip(axs, [("sep", "Separation"), ("w2", "W2 (mag)"), ("cls", "Spectral class")]):
    g = i.groupby(col, observed=False).found.agg(["sum", "size"])
    x = np.arange(len(g)); f = g["sum"] / g["size"].replace(0, np.nan)
    lo, hi = zip(*[ci(k, n) if n else (np.nan, np.nan) for k, n in zip(g["sum"], g["size"])])
    ax.errorbar(x, f, yerr=[f - np.array(lo), np.array(hi) - f], fmt="o", color=mark, ms=7, lw=2, capsize=0)
    for xi, (k, n) in zip(x, zip(g["sum"], g["size"])):
        ax.text(xi, 0.04, f"{k}/{n}", ha="center", color=ink, fontsize=9)
    ax.set_xticks(x, g.index.astype(str)); ax.set_title(title, color=ink, fontsize=11)
    ax.set_ylim(0, 1.05); ax.grid(axis="y", color=grid); ax.set_axisbelow(True)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
axs[0].set_ylabel("Fraction of known companions found", color=ink)
k, n = int(i.found.sum()), len(i)
fig.suptitle(f"Wide ultracool companions, held-out half: {k}/{n} found ({k/n:.0%}); 68% intervals", color=ink, fontsize=12)
fig.tight_layout(); out = REPO / "data/derived/companions/completeness.png"; fig.savefig(out, dpi=150); print(out)
