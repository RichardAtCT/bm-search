"""Old metal-poor isochrone selection in DECam g, g-r (AB, dereddened).
MIST v1.2, [Fe/H]=-2.0, age 12.6 Gyr (log 10.1). Phases kept: MS(0), RGB(2), CHeB/HB(3), EAGB(4).
Selection: a star at absolute magnitude M_g=g-DM is kept if its colour lies within
w = sqrt(w0^2 + (k*sigma_gr)^2) of any isochrone point within +-dmag in magnitude.
"""
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
ISO_FILE = "/tmp/mws/ext/iso/MIST_v1.2_vvcrit0.4_DECam/MIST_v1.2_feh_m2.00_afe_p0.0_vvcrit0.4_DECam.iso.cmd"

def load_iso(path=ISO_FILE, logage=10.1):
    rows = []; cols = None
    for line in open(path):
        if line.startswith("# EEP"):
            cols = line[1:].split()
        elif not line.startswith("#") and line.strip():
            rows.append(line.split())
    d = pd.DataFrame(rows, columns=cols).astype(float)
    d = d[np.isclose(d.log10_isochrone_age_yr, logage) & d.phase.isin([0, 2, 3, 4])]
    d = d[d.DECam_g < 8.5]  # drop very faint MS we never reach
    return d.sort_values("EEP").reset_index(drop=True)

class IsoSelector:
    def __init__(self, w0=0.1, k=2.0, dmag=0.05, maxw=0.3):
        d = load_iso(); self.w0, self.k, self.maxw = w0, k, maxw
        # densify along EEP: interpolate per branch so the point spacing is < 0.01 mag
        pts = []
        for ph, b in d.groupby("phase"):
            g = b.DECam_g.values; c = (b.DECam_g - b.DECam_r).values
            for i in range(len(g) - 1):
                n = int(max(abs(g[i+1]-g[i]) / 0.01, abs(c[i+1]-c[i]) / 0.005, 1)) + 1
                t = np.linspace(0, 1, n, endpoint=False)
                pts.append(np.c_[c[i] + t*(c[i+1]-c[i]), g[i] + t*(g[i+1]-g[i])])
            pts.append(np.c_[c[-1:], g[-1:]])
        self.pts = np.vstack(pts)  # (colour, Mg)
        self.dmag = dmag
        self.scale = 1.0
    def select(self, g, gr, sig_gr, dm):
        """Boolean mask: star (g, g-r, sigma_gr) consistent with isochrone at distance modulus dm."""
        Mg = g - dm
        w = np.minimum(np.sqrt(self.w0**2 + (self.k*sig_gr)**2), self.maxw)
        # for each star, find iso points with |Mg_iso - Mg| < dmag, take min colour distance
        order = np.argsort(self.pts[:, 1]); P = self.pts[order]
        lo = np.searchsorted(P[:, 1], Mg - self.dmag); hi = np.searchsorted(P[:, 1], Mg + self.dmag)
        out = np.zeros(len(g), bool)
        # vectorised: per star scan small window (typically < 50 pts)
        for j in np.nonzero(hi > lo)[0]:
            if np.min(np.abs(P[lo[j]:hi[j], 0] - gr[j])) < w[j]: out[j] = True
        return out

class FastIso(IsoSelector):
    """Lookup-table version: D[c, M] = min |colour - iso colour| over iso points with |M_iso - M| < dmag."""
    def __init__(self, cmin=-0.8, cmax=1.6, dc=0.005, Mmin=-4.0, Mmax=9.0, dM=0.01, **kw):
        super().__init__(**kw)
        self.cg = np.arange(cmin, cmax, dc); self.Mg = np.arange(Mmin, Mmax, dM)
        D = np.full((len(self.Mg), len(self.cg)), 9.0)
        P = self.pts
        for i, M in enumerate(self.Mg):
            sel = np.abs(P[:, 1] - M) < self.dmag
            if sel.any():
                D[i] = np.min(np.abs(self.cg[None, :] - P[sel, 0][:, None]), axis=0)
        self.D = D; self.c0, self.dc, self.M0, self.dM = cmin, dc, Mmin, dM
    def select(self, g, gr, sig_gr, dm):
        w = np.minimum(np.sqrt(self.w0**2 + (self.k*sig_gr)**2), self.maxw)
        i = np.round((g - dm - self.M0)/self.dM).astype(int); j = np.round((gr - self.c0)/self.dc).astype(int)
        ok = (i >= 0) & (i < len(self.Mg)) & (j >= 0) & (j < len(self.cg))
        out = np.zeros(len(g), bool); out[ok] = self.D[i[ok], j[ok]] < w[ok]
        return out
