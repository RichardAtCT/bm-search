"""Exploratory (post-freeze, not preregistered): proper-motion-cleaned DR11 profile across a claimed stream track.
Gaia DR4 (GAVO gaia.dr4lite) G < 20.7, parallax - 3 sigma < 0.2 mas, in a PM box around the track, matched to the
DR11 stars of the targeted test (1"). A star is kept if on the isochrone at the local DM and
|pm - pm_track(phi1)|^2 < 0.5^2 + (2 sigma_pm)^2. Nulls: the same with the PM window shifted by 2 mas/yr in
four directions. Profile vs phi2 fitted as in track_test (quadratic + Gaussian, |phi2| <= 8)."""
import sys, os, json, numpy as np, pandas as pd, healpy as hp
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(__file__))
from gaia_pm import tap
from track_test import track_frame, to_stream, gauss_fit
from scipy.spatial import cKDTree
name, sig = sys.argv[1], float(sys.argv[2])
if name == "Serpens-24":
    t = pd.read_csv("/tmp/streams/ext/serp24/orbit_model.csv"); t = t[(t.ra >= 208) & (t.ra <= 244)]
else:
    t = pd.read_csv("/tmp/streams/config/corbor_orbit_track.csv"); t = t[(t.ra >= 229.75) & (t.ra <= 247.64)].sort_values("t")
t = t.loc[~t.ra.round(6).duplicated()]
P, s = track_frame(t.ra.values, t.dec.values)
pmra_t = np.interp(np.linspace(0, 1, len(P)), np.linspace(0, 1, len(t)), t.pmra.values)
pmde_t = np.interp(np.linspace(0, 1, len(P)), np.linspace(0, 1, len(t)), t.pmdec.values)
lo_ra, hi_ra = pmra_t.min() - 3, pmra_t.max() + 3; lo_de, hi_de = pmde_t.min() - 3, pmde_t.max() + 3
# cone centres: along track every 2.5 deg, phi2 offsets -7.5..7.5 step 2.5
cen = []
for k in range(0, len(P), max(1, int(2.5/0.05))):
    v = P[k]; tdir = P[min(k+1, len(P)-1)] - P[max(k-1, 0)]; nrm = np.cross(v, tdir); nrm /= np.linalg.norm(nrm)
    for o in np.arange(-7.5, 7.51, 2.5):
        w = np.cos(np.radians(o))*v + np.sin(np.radians(o))*nrm; cen.append(hp.vec2ang(w, lonlat=True))
ESA = "https://gea.esac.esa.int/tap-server/tap/sync"
def q(c):
    ra, dec = float(np.ravel(c[0])[0]), float(np.ravel(c[1])[0])
    adql = (f"SELECT source_id, ra, dec, phot_g_mean_mag, parallax, parallax_error, pmra, pmdec, pmra_error, pmdec_error, ruwe "
            f"FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.4f}, {dec:.4f}, 1.5)) "
            f"AND phot_g_mean_mag < 20.7 AND parallax - 3*parallax_error < 0.2 "
            f"AND pmra BETWEEN {lo_ra:.2f} AND {hi_ra:.2f} AND pmdec BETWEEN {lo_de:.2f} AND {hi_de:.2f}")
    try: return tap(adql, ESA)
    except RuntimeError as e:
        if "truncated" in str(e): raise
        # GAVO aborts slow sync queries: tile the 1.5 deg cone into 7 circles of 0.8 deg (centre + 6 at 1.3 deg)
        v0 = hp.ang2vec(ra, dec, lonlat=True); e1 = np.cross([0, 0, 1], v0); e1 /= np.linalg.norm(e1); e2 = np.cross(v0, e1)
        out = []
        for k in range(7):
            if k == 0: w = v0
            else:
                a = np.radians(60*k); d = np.radians(1.3); w = np.cos(d)*v0 + np.sin(d)*(np.cos(a)*e1 + np.sin(a)*e2)
            r2, d2 = hp.vec2ang(w, lonlat=True)
            out.append(tap(adql.replace(f"CIRCLE('ICRS', {ra:.4f}, {dec:.4f}, 1.5)", f"CIRCLE('ICRS', {float(r2[0]):.4f}, {float(d2[0]):.4f}, 0.8)"), ESA))
        return pd.concat(out).drop_duplicates("source_id")
with ThreadPoolExecutor(4) as ex: G = pd.concat(list(ex.map(q, cen))).drop_duplicates("source_id")
G = G[G.ruwe < 1.4]
st = pd.read_parquet(f"/tmp/streams/runs/targets/{name}_stars.parquet")
tree = cKDTree(hp.ang2vec(st.ra.values, st.dec.values, lonlat=True))
d, j = tree.query(hp.ang2vec(G.ra.values, G.dec.values, lonlat=True), distance_upper_bound=np.radians(1/3600))
ok = np.isfinite(d); G = G[ok]; M = st.iloc[j[ok]].reset_index(drop=True); G = G.reset_index(drop=True)
_, _, idx = to_stream(G.ra.values, G.dec.values, P, s)
spm = np.hypot(G.pmra_error, G.pmdec_error)/np.sqrt(2)
prof = json.load(open(f"/tmp/streams/runs/targets/{name}_profile.json")); x = np.array(prof["x"]); e = np.array(prof["expo"])
edges = np.arange(-8.0, 8.01, 0.25); good = e > 0.3*np.median(e)
res = {"name": name, "n_gaia_matched": int(len(G))}
for tag, (dx, dy) in {"track": (0, 0), "null+ra": (2, 0), "null-ra": (-2, 0), "null+de": (0, 2), "null-de": (0, -2)}.items():
    dpm = np.hypot(G.pmra - (pmra_t[idx] + dx), G.pmdec - (pmde_t[idx] + dy))
    for filt in ["on", "red1"]:
        sel = M[filt].values & (dpm**2 < 0.5**2 + (2*spm)**2)
        n = np.histogram(M.phi2[sel], edges)[0].astype(float)
        A, sA, Z, _ = gauss_fit(x[good], n[good], e[good], sig)
        res[f"{tag}_{filt}"] = dict(n=int(sel.sum()), A_per_deg=round(float(A), 2), err=round(float(sA), 2), Z=round(float(Z), 2),
                                    n_in=int((np.abs(M.phi2[sel]) < sig).sum()), n_side=int(((np.abs(M.phi2[sel]) > 3) & (np.abs(M.phi2[sel]) < 8)).sum()))
        if tag == "track" and filt == "on": res["profile_on"] = n.tolist()
json.dump(res, open(f"/tmp/streams/runs/targets/{name}_pmclean.json", "w"), indent=1)
for k, v in res.items():
    if k != "profile_on": print(k, v)
