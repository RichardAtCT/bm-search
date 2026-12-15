"""Independent DR11 (DECam) check of Skydex-Pup1 (GDR4 J0752.7-4804; Wolk 2026 Skydex entry)."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats; from mfilter import tangent; from inject import sample_pop
RA, DEC = 118.17992, -48.06761; PM = (-1.562, 2.836)
d = pd.read_parquet("/tmp/mws/data/sweeps/sweep-115m050-120m045.parquet")   # PSF-type DR11 stars, all maskbits kept
x, y = tangent(d.ra.values, d.dec.values, RA, DEC); d["rad"] = np.hypot(x, y)*60; d = d[d.rad < 40].copy()
ga = pd.read_parquet("/tmp/mws/out/pup1_gaia.parquet")
gx, gy = tangent(ga.ra.values, ga.dec.values, RA, DEC); ga["r"] = np.hypot(gx, gy)*60
dpm = np.hypot(ga.pmra - PM[0], ga.pmdec - PM[1]); epm = np.hypot(ga.pmra_error, ga.pmdec_error)
ga["mem"] = (dpm < 0.3 + 2*epm) & (ga.parallax - 0.25 < 3*ga.parallax_error) & (ga.ruwe < 1.4)
R_IN, A_IN = 1.2, np.pi*1.2**2; A_BG = np.pi*(30**2 - 15**2)
core = d[d.rad < R_IN]; bg = d[(d.rad > 15) & (d.rad < 30)]
bins = np.arange(16, 23.51, 0.5)
nc, _ = np.histogram(core.g, bins); nb, _ = np.histogram(bg.g, bins); eb = nb*A_IN/A_BG
res = {}
for lo, hi, lab in [(16, 20.4, "bright"), (20.4, 23.5, "faint")]:
    o = ((core.g >= lo) & (core.g < hi)).sum(); e = ((bg.g >= lo) & (bg.g < hi)).sum()*A_IN/A_BG
    res[lab] = (o, e); print(f"{lab} g {lo}-{hi}: observed {o}, background {e:.1f}, excess {o-e:+.1f} +- {np.sqrt(e):.1f}")
gm = ga[ga.mem & (ga.r < R_IN)]; gb = ga[ga.mem & (ga.r > 15) & (ga.r < 30)]
nmem = len(gm); nmem_bg = len(gb)*A_IN/A_BG; print(f"Gaia PM-selected in {R_IN}': {nmem} vs {nmem_bg:.2f} background")
rng = np.random.default_rng(1); g_, r_ = sample_pop(-6, rng)
pred = {}
for dm in (15.4, 16.1):
    G = g_ + dm; ratio = ((G >= 20.4) & (G < 23.5)).sum()/((G < 20.4) & (G > 16)).sum()
    pred[dm] = ratio*(res["bright"][0] - res["bright"][1]); print(f"DM {dm}: faint/bright ratio {ratio:.1f} -> expected faint excess {pred[dm]:.0f}")
o, e = res["faint"]; print("P(faint <= observed | expected excess at DM 15.4) =", stats.poisson.cdf(o, e + pred[15.4]))
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
sub = bg.sample(int(len(bg)*A_IN/A_BG*3), random_state=1)
ax[0].scatter(sub.g - sub.r, sub.g, s=4, c="0.7", label=f"annulus, 3x {R_IN}' area")
ax[0].scatter(core.g - core.r, core.g, s=10, c="k", label=f"inside {R_IN}' (DR11 PSF stars)")
from astropy.coordinates import SkyCoord; import astropy.units as u
if nmem:
    c1 = SkyCoord(core.ra.values*u.deg, core.dec.values*u.deg); c2 = SkyCoord(gm.ra.values*u.deg, gm.dec.values*u.deg)
    i, s2, _ = c2.match_to_catalog_sky(c1); k = s2.arcsec < 1
    ax[0].scatter((core.g - core.r).values[i[k]], core.g.values[i[k]], s=60, facecolors="none", edgecolors="r", label="Gaia DR4 PM members")
ax[0].set_ylim(24, 16); ax[0].set_xlim(-0.3, 1.6); ax[0].set_xlabel("g - r (DR11, dereddened)"); ax[0].set_ylabel("g"); ax[0].legend(fontsize=7, loc="lower left")
ax[0].axhline(20.4, ls=":", c="b"); ax[0].axhline(23.5, ls=":", c="b")
ax[1].step(bins[:-1], nc, where="post", c="k", label=f"inside {R_IN}'"); ax[1].step(bins[:-1], eb, where="post", c="0.5", label="background")
ex = res["bright"][0] - res["bright"][1]
for dm, col in ((15.4, "r"), (16.1, "m")):
    G = g_ + dm; h, _ = np.histogram(G, bins); sc = ex/((G < 20.4) & (G > 16)).sum()
    ax[1].step(bins[:-1], eb + h*sc, where="post", c=col, ls="--", label=f"bg + old cluster at DM {dm} scaled to bright excess")
ax[1].set_xlabel("g"); ax[1].set_ylabel(f"stars per 0.5 mag in {R_IN}'"); ax[1].legend(fontsize=7)
rb = np.arange(0, 10.01, 0.5); ra_ = 0.5*(rb[1:] + rb[:-1])
for lo, hi, col in ((16, 20.4, "k"), (20.4, 23.5, "b")):
    s = d[(d.g >= lo) & (d.g < hi)]; h, _ = np.histogram(s.rad, rb); a = np.pi*(rb[1:]**2 - rb[:-1]**2)
    bgd = ((bg.g >= lo) & (bg.g < hi)).sum()/A_BG
    ax[2].errorbar(ra_, h/a/bgd, yerr=np.sqrt(np.maximum(h, 1))/a/bgd, fmt="o-", c=col, ms=3, label=f"DR11 {lo}<g<{hi}")
ax[2].axhline(1, c="0.5"); ax[2].set_xlabel("radius (arcmin)"); ax[2].set_ylabel("density / background"); ax[2].legend(fontsize=8)
fig.suptitle(f"Skydex-Pup1 (118.180, -48.068) in Legacy Surveys DR11 DECam: bright excess {ex:+.0f} stars but faint excess {o-e:+.0f} (old-cluster prediction +{pred[15.4]:.0f} to +{pred[16.1]:.0f})", fontsize=10)
fig.tight_layout(); fig.savefig("/tmp/mws/out/pup1_check.png", dpi=110)
