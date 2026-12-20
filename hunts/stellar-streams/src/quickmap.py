import sys, numpy as np, healpy as hp, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, "/tmp/streams/src")
from footprint import load
from finder import background, background_template
F = load(); key = sys.argv[1]; ra0, dec0 = float(sys.argv[2]), float(sys.argv[3]); out = sys.argv[4]
SYS = {k: F[k] for k in ["depth_g", "depth_r", "ebv"] + (["psf_g", "psf_r"] if "psf_g" in F else [])}
bg = background_template(F["n_"+key], F["n_comp"], F["cov"], F["usable"], 3.0, 0.5) if len(sys.argv) < 6 else background(F["n_"+key], F["cov"], F["usable"], 3.0)
E = bg*F["cov"]; N = F["n_"+key]
res = np.where(F["usable"] & (E > 0), (N - E), np.nan)
# smooth residual a bit for display
r = hp.reorder(np.nan_to_num(res), n2r=True); u = hp.reorder(F["usable"].astype(float), n2r=True)
sr = hp.smoothing(r, sigma=np.radians(0.25)); su = hp.smoothing(u, sigma=np.radians(0.25))
img = hp.reorder(np.where(su > 0.5, sr/np.maximum(su, 1e-3), hp.UNSEEN), r2n=True)
Es = hp.reorder(hp.smoothing(hp.reorder(E, n2r=True), sigma=np.radians(0.25)), r2n=True)
img = np.where(img != hp.UNSEEN, img/np.sqrt(np.maximum(Es, 1e-3)/(4*np.pi*0.25**2/hp.nside2pixarea(512, True))), hp.UNSEEN)
hp.gnomview(img, rot=(ra0, dec0), xsize=1100, reso=3.0, nest=True, min=-3, max=3, cmap="gray_r", title=key, notext=True)
hp.graticule(dpar=10, dmer=10)
plt.savefig(out, dpi=90)
