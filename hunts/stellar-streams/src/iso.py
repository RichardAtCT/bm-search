"""Old metal-poor isochrone selection in DECam g, g-r (AB, dereddened).
MIST v1.2 [Fe/H]=-2.0 (default), age 12.6 Gyr (log 10.1); phases MS, RGB, CHeB/HB, EAGB.
A star with absolute magnitude M_g = g - DM is selected if its colour lies within
w = min(sqrt(w0^2 + (k*sigma_gr)^2), maxw) of the isochrone colour at that magnitude (+-dmag)."""
import numpy as np, pandas as pd
ISO_DIR = "/tmp/streams/ext/iso/MIST_v1.2_vvcrit0.4_DECam/"

def load_iso(feh="m2.00", logage=10.1):
    path = ISO_DIR + f"MIST_v1.2_feh_{feh}_afe_p0.0_vvcrit0.4_DECam.iso.cmd"
    rows = []; cols = None
    for line in open(path):
        if line.startswith("# EEP"): cols = line[1:].split()
        elif not line.startswith("#") and line.strip(): rows.append(line.split())
    d = pd.DataFrame(rows, columns=cols).astype(float)
    d = d[np.isclose(d.log10_isochrone_age_yr, logage) & d.phase.isin([0, 2, 3, 4])]
    d = d[d.DECam_g < 9.0]
    return d.sort_values("EEP").reset_index(drop=True)

class FastIso:
    """Lookup table D[M, c] = min |colour - iso colour| over iso points with |M_iso - M| < dmag.
    colour_shift moves the whole isochrone in g-r (used for the off-isochrone control filters)."""
    def __init__(self, feh="m2.00", w0=0.06, k=2.0, dmag=0.05, maxw=0.25, colour_shift=0.0,
                 cmin=-0.8, cmax=1.8, dc=0.005, Mmin=-4.0, Mmax=9.0, dM=0.01):
        d = load_iso(feh); pts = []
        for ph, b in d.groupby("phase"):
            g = b.DECam_g.values; c = (b.DECam_g - b.DECam_r).values + colour_shift
            for i in range(len(g) - 1):
                n = int(max(abs(g[i+1]-g[i]) / 0.01, abs(c[i+1]-c[i]) / 0.005, 1)) + 1
                t = np.linspace(0, 1, n, endpoint=False)
                pts.append(np.c_[c[i] + t*(c[i+1]-c[i]), g[i] + t*(g[i+1]-g[i])])
            pts.append(np.c_[c[-1:], g[-1:]])
        P = np.vstack(pts); self.pts = P
        self.w0, self.k, self.maxw = w0, k, maxw
        self.cg = np.arange(cmin, cmax, dc); self.Mg = np.arange(Mmin, Mmax, dM)
        D = np.full((len(self.Mg), len(self.cg)), 9.0)
        for i, M in enumerate(self.Mg):
            sel = np.abs(P[:, 1] - M) < dmag
            if sel.any(): D[i] = np.min(np.abs(self.cg[None, :] - P[sel, 0][:, None]), axis=0)
        self.D = D; self.c0, self.dc, self.M0, self.dM = cmin, dc, Mmin, dM
    def select(self, g, gr, sig_gr, dm):
        w = np.minimum(np.sqrt(self.w0**2 + (self.k*sig_gr)**2), self.maxw)
        i = np.round((g - dm - self.M0)/self.dM).astype(int); j = np.round((gr - self.c0)/self.dc).astype(int)
        ok = (i >= 0) & (i < len(self.Mg)) & (j >= 0) & (j < len(self.cg))
        out = np.zeros(len(g), bool); out[ok] = self.D[i[ok], j[ok]] < w[ok]
        return out
