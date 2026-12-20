"""Geometry/statistics self-test: flat Poisson sky + one injected line; nulls should give Z ~ N(0,1)-like maxima."""
import numpy as np, healpy as hp, time
from finder import Patch, scan, endpoints, NSIDE
from known import gc_points
rng = np.random.default_rng(3)
P = Patch(330.0, -40.0, 20.0)
lam = 7.0
E = np.full(len(P.pix), lam); U = np.ones(len(P.pix), bool)
N = rng.poisson(lam, len(P.pix)).astype(float)
t = time.time(); s0 = scan(P, N, E, U, zmin=3.0); print("null scan s", round(time.time()-t, 1), "max Z", s0["Z"].max() if len(s0) else None, "n>=4.5", (s0["Z"] >= 4.5).sum())
# inject: line from (322,-45) to (334,-36) width 0.3, +1.5 stars/pixel inside
ra, dec = gc_points(322, -45, 334, -36, 0.02)
v = hp.ang2vec(ra, dec, lonlat=True)
pp = set()
for vv in v: pp.update(hp.query_disc(NSIDE, vv, np.radians(0.15), nest=True))
idx = np.isin(P.pix, list(pp)); N2 = N.copy(); N2[idx] += rng.poisson(1.5, idx.sum())
s = scan(P, N2, E, U, zmin=3.0); s = s[np.argsort(-s["Z"])][:3]
(a1, d1), (am, dm), (a2, d2) = endpoints(P, s)
for i in range(len(s)): print(s[i], (round(a1[i],2), round(d1[i],2)), (round(a2[i],2), round(d2[i],2)))
