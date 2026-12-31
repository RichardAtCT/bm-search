"""Final verdict per target, and the two figures. Reads out/spherex/types.csv and companion_fakes.csv."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from type_targets import OUT
from typing_fit import *

INK, MUTED, BLUE = "#1f1f1e", "#73726c", "#257de0"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#c9c7bf", "axes.spines.top": False, "axes.spines.right": False,
                     "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.labelcolor": INK, "font.family": "DejaVu Sans"})
EYE = {"CWISE J122344.86-343742.4": ("galaxy", "Legacy Surveys image: lies on the disc of a large spiral galaxy"),
       "CWISE J024936.98-363005.9": ("galaxy", "Legacy Surveys image: small elliptical galaxy; spectrum has a redshifted galaxy shape"),
       "CWISE J005222.86+305111.8": ("too faint", "seen only beyond 3.9 um (4.9 sigma at 4.2-4.95 um), as a T dwarf would be; no type"),
       "CWISE J134856.52-271241.5": ("young-looking late L", "no normal template fits; published L7 gamma does. Published spectrum: L6 gamma")}

o = pd.read_csv(OUT / "types.csv")
fk = pd.read_csv(OUT / "companion_fakes.csv")
t = o[~o.role.isin(["template", "validation"])].copy()
ver, note = [], []
for r in t.itertuples():
    if r.name in EYE:
        v, n = EYE[r.name]
    elif r.role == "candidate":
        v, n = r.type, "neighbour within one pixel" if r.blended else ""
    else:
        q = fk[(fk.name == r.name) & fk.fake_type.notna()]
        b = q.iloc[(q.fake_type - r.type_num).abs().argmin()]
        ok = abs(b.got_type - b.fake_type) <= 2 and abs(b.flux_ratio - 1) <= 0.3
        v = r.type if ok and r.usable else f"{r.type} (tentative)" if ok and r.snr_channel >= 3 and r.red_chi2 <= 2 else "not measurable"
        n = f"fake at same separation: {type_name(b.fake_type)} came back as {type_name(b.got_type)}, flux x{b.flux_ratio}"
        n += "" if r.usable else f"; {r.reason}"
    ver.append(v), note.append(n)
t["verdict"], t["verdict_note"] = ver, note
t.drop(columns=["key", "spt_lit_num", "peculiar_best", "peculiar_gain", "fit_sd"]).to_csv(OUT / "targets.csv", index=False)
print(t[["name", "verdict", "verdict_note"]].to_string())

Z = dict(np.load(DER / "templates.npz"))
young = load_templates("other")["L7 γ"]
show = [("CWISE J143102.58+742901.5", ""), ("CWISE J020853.16-683105.9", ""), ("CWISE J054146.94-403602.0", ""),
        ("CWISE J121046.59-333200.2", ""), ("CWISE J195727.62-763903.2", "companion, 72 pc"), ("CWISE J044322.24-083802.0", "Keck spectrum: L3"),
        ("CWISE J134856.52-271241.5", "published: L6γ"), ("CWISE J024936.98-363005.9", "actually a galaxy")]
fig, ax = plt.subplots(2, 4, figsize=(15, 6.6), sharex=True)
for a, (n, extra) in zip(ax.ravel(), show):
    r = o[o.name == n].iloc[0]
    d = pd.read_csv(OUT / f"spectra/{n.replace(' ', '_')}.csv")
    f, e = d.flux_ujy.values, d.err_ujy.values
    if "134856" in n:
        m, lab = chi2(f, e, young)[1] * young, "young L7γ template"
    else:
        q = fit_own(f, e, Z)
        m, lab = q["scale"] * Z["T"][np.argmin(abs(Z["grid"] - q["mean"]))], f"{r.type} comparison"
    a.errorbar(BINS, f / 1e3, e / 1e3, fmt="o", ms=3, color=INK, ecolor="#c9c7bf", elinewidth=1, label="SPHEREx data", zorder=2)
    a.plot(BINS, m / 1e3, color=BLUE, lw=2, label=lab, zorder=3)
    a.set_title(n.replace("CWISE ", "") + (f"\n{extra}" if extra else "\n "), fontsize=10, loc="left")
    a.set_ylim(min(0, np.nanpercentile(f, 1)) / 1e3, 1.35 * np.nanpercentile(f, 98) / 1e3)
    a.legend(frameon=False, fontsize=8.5, loc="upper left", handlelength=1.4)
for a in ax[1]: a.set_xlabel("Wavelength (µm)")
for a in ax[:, 0]: a.set_ylabel("Flux (mJy)")
fig.tight_layout()
fig.savefig(OUT / "spectra.png", dpi=150)

v = o[o.role == "validation"]
fig, a = plt.subplots(figsize=(6, 5.6))
x = np.array([5.5, 17.5])
a.fill_between(x, x - 1, x + 1, color="#e9e7df", lw=0, zorder=0)
a.plot(x, x, color=MUTED, lw=1, zorder=1)
rng = np.random.default_rng(1)
a.scatter(v.spt_lit_num + rng.uniform(-.12, .12, len(v)), v.type_num, s=42, color=BLUE, edgecolor="white", lw=1, zorder=2)
tk = np.arange(6, 18, 2)
a.set(xticks=tk, yticks=tk, xticklabels=[type_name(k) for k in tk], yticklabels=[type_name(k) for k in tk], xlim=x, ylim=x,
      xlabel="Published type", ylabel="Our SPHEREx type")
a.set_title("67 known dwarfs as faint as our candidates\nBand: within 1 subtype", fontsize=10, loc="left")
fig.tight_layout()
fig.savefig(OUT / "control_test.png", dpi=150)
