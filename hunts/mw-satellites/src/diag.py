"""Diagnostic figure for a candidate: iso-filtered density map, CMD inner vs annulus, Gaia PM plot, radial profile."""
import sys, os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from pmstage import ls_cone, F
from gaiapm import gaia_cone, match, reflex_pm
from mfilter import tangent
from iso import load_iso
def diag(ra, dec, dm, ap, out, title=""):
    r_ap = float(np.clip(2*ap, 3, 12))/60
    ls = ls_cone(ra, dec, 0.8); gr = (ls.g - ls.r).values; sg = 1.0857*np.hypot(1/ls.snr_g, 1/ls.snr_r).values
    m = F.select(ls.g.values, gr, sg, dm) & (ls.g.values < 23.5) & (ls.g.values > 16)
    x, y = tangent(ls.ra.values, ls.dec.values, ra, dec); r = np.hypot(x, y)
    fig, ax = plt.subplots(1, 4, figsize=(20, 5))
    H, xe, ye = np.histogram2d(x[m], y[m], bins=80, range=[[-0.8, 0.8], [-0.8, 0.8]])
    from scipy.ndimage import gaussian_filter
    ax[0].imshow(gaussian_filter(H.T, max(1, ap/60/0.02/2)), origin="lower", extent=[-0.8, 0.8, -0.8, 0.8], cmap="Greys")
    ax[0].add_patch(plt.Circle((0, 0), r_ap, fill=False, color="r")); ax[0].invert_xaxis()
    ax[0].set_title(f"iso-filtered DR11 stars, DM {dm}"); ax[0].set_xlabel("dRA [deg]"); ax[0].set_ylabel("dDec [deg]")
    inn = r < r_ap; ann = (r > 0.25) & (r < 0.75); w = r_ap**2/(0.75**2 - 0.25**2)
    I = load_iso(); ax[1].plot(I.DECam_g - I.DECam_r, I.DECam_g + dm, "r-", lw=1)
    ax[1].scatter(gr[ann], ls.g.values[ann], s=1, c="0.7", rasterized=True, label=f"annulus (x{w:.3f} area)")
    ax[1].scatter(gr[inn], ls.g.values[inn], s=8, c="k", label="inside aperture")
    ax[1].set_xlim(-0.5, 1.3); ax[1].set_ylim(24, 16); ax[1].set_xlabel("g-r"); ax[1].set_ylabel("g"); ax[1].legend(fontsize=7)
    ga = gaia_cone(round(ra, 4), round(dec, 4), 0.8); M = match(ls[m & (ls.g.values < 21.8)], ga)
    D = 10**((dm - 10)/5); rp = reflex_pm(ra, dec, D)
    M = M[(M.ruwe < 1.4) & (M.parallax - 1/D < 3*M.parallax_error)]
    xm, ym = tangent(M.ra.values, M.dec.values, ra, dec); rm = np.hypot(xm, ym)
    a = (rm > 0.25) & (rm < 0.75); i = rm < r_ap
    ax[2].scatter(M.pmra[a], M.pmdec[a], s=2, c="0.7"); ax[2].errorbar(M.pmra[i], M.pmdec[i], xerr=M.pmra_error[i], yerr=M.pmdec_error[i], fmt="o", ms=3, c="k")
    ax[2].plot(*rp, "r+", ms=15); ax[2].set_xlim(rp[0]-6, rp[0]+6); ax[2].set_ylim(rp[1]-6, rp[1]+6)
    ax[2].set_xlabel("pmra [mas/yr]"); ax[2].set_ylabel("pmdec"); ax[2].set_title("Gaia DR4, iso-selected, g<21.8 (red + = reflex)")
    bins = np.linspace(0, 0.75, 31); c, _ = np.histogram(r[m], bins); A = np.pi*(bins[1:]**2 - bins[:-1]**2)*3600
    ax[3].errorbar(0.5*(bins[1:] + bins[:-1])*60, c/A, yerr=np.sqrt(c)/A, fmt="o"); ax[3].set_xlabel("r [arcmin]"); ax[3].set_ylabel("stars/arcmin^2")
    fig.suptitle(title or f"({ra:.3f}, {dec:+.3f}) DM {dm} ap {ap}'"); fig.tight_layout(); fig.savefig(out, dpi=80); plt.close(fig)
if __name__ == "__main__":
    ra, dec, dm, ap = map(float, sys.argv[1:5]); diag(ra, dec, dm, ap, sys.argv[5])
