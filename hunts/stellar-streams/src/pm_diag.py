"""Exploratory: where along Serpens-24 the Gaia-PM-cleaned excess sits (phi1), and how close it is to Pal 5 / masks."""
import sys, json, numpy as np, pandas as pd, healpy as hp
exec(open("/tmp/streams/src/pm_track.py").read().split("res = {")[0].replace("name = sys.argv[1]", "name = sys.argv[1]"))
dpm = np.hypot(G.pmra - pmra_t[idx], G.pmdec - pmde_t[idx]); sel = M["on"].values & (dpm**2 < 0.5**2 + (2*spm)**2)
S = M[sel].copy(); S["pmra"] = G.pmra[sel].values; S["pmdec"] = G.pmdec[sel].values; S["G"] = G.phot_g_mean_mag[sel].values
print("track PM range", pmra_t.min(), pmra_t.max(), pmde_t.min(), pmde_t.max())
inn = np.abs(S.phi2) < sig; side = (np.abs(S.phi2) > 3) & (np.abs(S.phi2) < 8)
bins = np.arange(np.floor(S.phi1.min()), S.phi1.max() + 4, 4)
a = np.histogram(S.phi1[inn], bins)[0]; b = np.histogram(S.phi1[side], bins)[0]
f = (2*sig)/10.0
for lo, x, y in zip(bins, a, b): print(f"phi1 {lo:6.1f}-{lo+4:5.1f}: in {x:4d} expected {y*f:6.1f} excess {x-y*f:6.1f}")
g = pd.read_csv("/tmp/streams/config/galstreams_track_points.csv"); p5 = g[g.name == "Pal5"]
v5 = hp.ang2vec(p5.ra.values, p5.dec.values, lonlat=True); vs = hp.ang2vec(S.ra.values, S.dec.values, lonlat=True)
dmin = np.degrees(np.arccos(np.clip((vs @ v5.T).max(1), -1, 1))); S["d_pal5"] = dmin
print("in-band stars d_pal5 quantiles", np.percentile(dmin[inn], [5, 25, 50]).round(2), " side:", np.percentile(dmin[side], [5, 25, 50]).round(2))
print(S[inn].sort_values("phi1")[["ra", "dec", "phi1", "phi2", "g", "gr", "G", "pmra", "pmdec", "d_pal5"]].describe().round(2))
S.to_parquet(f"/tmp/streams/runs/targets/{name}_pmsel.parquet")
