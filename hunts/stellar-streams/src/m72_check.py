"""Exploratory: near-miss group 13 (passes 0.41 deg from M72/NGC 6981). Redo gaia_pm.test excluding Gaia stars
within R deg of M72, from cached cones."""
import os, sys, numpy as np, pandas as pd, healpy as hp
os.environ["GAIA_ESA"] = "1"; sys.path.insert(0, "/tmp/streams/src")
import gaia_pm
m = hp.ang2vec(313.365, -12.537, lonlat=True); orig = gaia_pm.cone_stars
for R in (0.0, 0.5, 1.0, 1.5):
    def cs(ra, dec, r=0.6, R=R):
        G = orig(ra, dec, r); v = hp.ang2vec(G.ra.values, G.dec.values, lonlat=True)
        return G[np.degrees(np.arccos(np.clip(v @ m, -1, 1))) > R]
    gaia_pm.cone_stars = cs
    print(R, gaia_pm.test(316.8805759058341, -16.88579154794662, 312.29987232046767, -10.290607132176198, 17.0), flush=True)
