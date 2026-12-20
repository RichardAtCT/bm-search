"""Validate track_test on known dev-region streams (ATLAS-Aliqa Uma, Phoenix): the fitted Gaussian should be significant."""
import sys, numpy as np, pandas as pd; sys.path.insert(0, "/tmp/streams/src")
from track_test import run
masks = pd.read_csv("/tmp/streams/config/masks.csv")
g = pd.read_csv("/tmp/streams/config/galstreams_track_points.csv")
for name, sig in [("AAU-ATLAS", 0.25), ("Phoenix", 0.15), ("Indus", 0.4)]:
    t = g[g.name == name].copy()
    # order along the track by projecting on the first principal direction
    t = t.iloc[::max(1, len(t)//60)]
    dm = 5*np.log10(t.d_kpc.values*100)
    res, prof, st = run(name, t.ra.values, t.dec.values, dm, sig, (0, 999), masks, "/tmp/streams/runs/validate", extra_sigmas=(0.5,))
    print(name, {k: (round(res[k]["A_stars"]), round(res[k]["A_err"], 1), round(res[k]["Z"], 1)) for k in ["on", "red1", "red2"]}, "len", round(res["track_length_deg"], 1))
