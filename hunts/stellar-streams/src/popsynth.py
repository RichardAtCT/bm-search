"""Simple stellar population for injections and predictions: MIST v1.2 DECam [Fe/H]=-2, 12.6 Gyr,
Kroupa (2001) IMF from 0.1 Msun to the tip of the isochrone. V from DECam g, r via V = g - 0.5784(g-r) - 0.0038
(Jordi et al. 2006, SDSS; adequate for normalising surface brightness)."""
import numpy as np, pandas as pd
from iso import ISO_DIR

def load_full(feh="m2.00", logage=10.1):
    path = ISO_DIR + f"MIST_v1.2_feh_{feh}_afe_p0.0_vvcrit0.4_DECam.iso.cmd"
    rows = []; cols = None
    for line in open(path):
        if line.startswith("# EEP"): cols = line[1:].split()
        elif not line.startswith("#") and line.strip(): rows.append(line.split())
    d = pd.DataFrame(rows, columns=cols).astype(float)
    d = d[np.isclose(d.log10_isochrone_age_yr, logage) & d.phase.isin([0, 2, 3, 4])].sort_values("initial_mass")
    return d.reset_index(drop=True)

def kroupa_sample(n, mmin, mmax, rng):
    # piecewise power law: alpha=1.3 (m<0.5), 2.3 (m>=0.5)
    edges = [mmin, 0.5, mmax] if mmax > 0.5 else [mmin, mmax]
    alphas = [1.3, 2.3][:len(edges)-1]
    # relative weights of segments (continuous at 0.5)
    w = []; k = 1.0
    for i, a in enumerate(alphas):
        lo, hi = edges[i], edges[i+1]
        if i == 1: k = 0.5**(-1.3) / 0.5**(-2.3)
        w.append(k * (hi**(1-a) - lo**(1-a)) / (1-a))
    w = np.array(w) / sum(w)
    seg = rng.choice(len(alphas), size=n, p=w)
    u = rng.random(n); m = np.empty(n)
    for i, a in enumerate(alphas):
        s = seg == i; lo, hi = edges[i], edges[i+1]
        m[s] = (lo**(1-a) + u[s]*(hi**(1-a) - lo**(1-a)))**(1/(1-a))
    return m

class SSP:
    def __init__(self, feh="m2.00"):
        d = load_full(feh); self.d = d
        self.m = d.initial_mass.values; self.G = d.DECam_g.values; self.R = d.DECam_r.values
        self.mmax = self.m.max(); self.mmin = max(0.1, self.m.min())
    def draw(self, n, rng):
        m = kroupa_sample(n, self.mmin, self.mmax, rng)
        return np.interp(m, self.m, self.G), np.interp(m, self.m, self.R)
    def mean_flux_V(self, rng, n=2_000_000):
        g, r = self.draw(n, rng); V = g - 0.5784*(g - r) - 0.0038
        return np.mean(10**(-0.4*V))   # per star, absolute (10 pc)
    def n_stars_for_MV(self, MV, rng):
        return int(round(10**(-0.4*MV) / self.mean_flux_V(rng)))
