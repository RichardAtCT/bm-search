"""Frozen targeted tests of Serpens-24 and CorBor-Serpens (prereg section 'Targeted tests')."""
import sys, json, numpy as np, pandas as pd; sys.path.insert(0, "/tmp/streams/src")
from track_test import run
masks = pd.read_csv("/tmp/streams/config/masks.csv")
g = pd.read_csv("/tmp/streams/config/galstreams_track_points.csv"); p5 = g[g.name == "Pal5"].iloc[::5]
masks = pd.concat([masks, pd.DataFrame(dict(name="Pal5tail", ra=p5.ra.values, dec=p5.dec.values, radius_deg=1.0))], ignore_index=True)
s = pd.read_csv("/tmp/streams/ext/serp24/orbit_model.csv"); s = s[(s.ra >= 208) & (s.ra <= 244)]
c = pd.read_csv("/tmp/streams/config/corbor_orbit_track.csv"); c = c[(c.ra >= 229.75) & (c.ra <= 247.64)].sort_values("t")
out = {}
for name, t, sig in [x for x in [("Serpens-24", s, 0.8), ("CorBor-Serpens", c, 0.49)] if x[0] in sys.argv[1:]]:
    res, prof, st = run(name, t.ra.values, t.dec.values, t.dm.values, sig, (0, 999), masks, "/tmp/streams/runs/targets", extra_sigmas=(0.5,))
    out[name] = res; print(name, json.dumps(res))
