import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from astropy.coordinates import SkyCoord; import astropy.units as u
c = pd.read_csv("out/cands_pm_all.csv"); v = pd.read_csv("out/passes_classified.csv")
t = pd.read_csv("out/truth_pm.csv"); t["pass"] = (t.p_sel <= 0.01) & (t.p_grp <= 0.01) & (t.n_grp >= 4)
inj = pd.read_csv("out/injections.csv")
fig = plt.figure(figsize=(15, 9.5))
ax = fig.add_subplot(2, 2, 1, projection="aitoff")
def xy(ra, dec):
    g = SkyCoord(np.asarray(ra)*u.deg, np.asarray(dec)*u.deg).galactic
    l = g.l.wrap_at(180*u.deg).radian; return -l, g.b.radian
x, y = xy(c.ra, c.dec); ax.scatter(x, y, s=1, c="0.75", label=f"5,901 imaging peaks (≥5.5σ) Gaia-tested")
for tier, col, m in (("explained", "tab:blue", "o"), ("wide unexplained", "tab:orange", "s"), ("compact lead", "tab:red", "*")):
    s = v[v.tier == tier]; x, y = xy(s.ra, s.dec); ax.scatter(x, y, s=18 if m != "*" else 60, c=col, marker=m, label=f"Gaia pass: {tier} ({len(s)})")
x, y = xy(t.ra, t.dec); ax.scatter(x, y, s=30, facecolors="none", edgecolors=np.where(t["pass"], "g", "k"), label=f"known systems: {t['pass'].sum()}/{len(t)} pass (green)")
x, y = xy([118.17992], [-48.06761]); ax.scatter(x, y, s=120, marker="x", c="m", label="Skydex-Pup1 (DR11 check)")
ax.grid(True, alpha=0.3); ax.set_xticklabels([]); ax.legend(fontsize=7, loc="lower left", bbox_to_anchor=(-0.05, -0.32), ncol=2)
ax.set_title("Legacy Surveys DR11 south, |b|>15°, 21,700 deg² (Galactic, l=0 centre)", fontsize=10)
# Pup1 panel
ax2 = fig.add_subplot(2, 2, 2)
from PIL import Image
im = Image.open("out/pup1_check.png"); w, h = im.size; ax2.imshow(im.crop((int(w*0.335), int(h*0.08), int(w*0.66), h))); ax2.axis("off")
ax2.set_title("Skydex-Pup1 in DR11: bright co-moving excess (+26) but no faint main sequence\n(observed −6 ± 7 stars at 20.4<g<23.5 vs ≥140 expected for an old cluster)", fontsize=9)
# completeness
ranges = [((16.5, 18.5), "20–50 kpc"), ((18.5, 20.5), "50–126 kpc"), ((20.5, 22.5), "126–316 kpc")]
for k, ((a, b), lab) in enumerate(ranges):
    axk = fig.add_subplot(2, 3, 4 + k); s = inj[(inj.dm >= a) & (inj.dm < b)]
    mb = np.arange(-6, 0.01, 1); rb = np.array([0.5, 0.9, 1.3, 1.7, 2.1, 2.5])
    H = np.full((len(mb) - 1, len(rb) - 1), np.nan)
    for i in range(len(mb) - 1):
        for j in range(len(rb) - 1):
            q = s[(s.Mv >= mb[i]) & (s.Mv < mb[i + 1]) & (np.log10(s.rh_pc) >= rb[j]) & (np.log10(s.rh_pc) < rb[j + 1])]
            if len(q): H[i, j] = (q.sig >= 5.5).mean()
    im2 = axk.imshow(H, origin="lower", extent=[rb[0], rb[-1], mb[0], mb[-1]], aspect="auto", vmin=0, vmax=1, cmap="viridis")
    axk.invert_yaxis(); axk.set_xlabel("log r_h [pc]"); axk.set_ylabel("M_V"); axk.set_title(f"imaging completeness, {lab}", fontsize=10)
fig.colorbar(im2, ax=fig.axes[-3:], shrink=0.8, label="fraction of 1,600 injections at ≥5.5σ")
fig.savefig("out/figure.png", dpi=110, bbox_inches="tight")
Image.open("out/figure.png").save("out/figure.webp", quality=88)
