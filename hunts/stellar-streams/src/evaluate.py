"""Evaluate a run: merge segments per variant, label known streams, control-based threshold, known recovery.
Usage: evaluate.py RUN.parquet REGION [Z_THR]"""
import sys, os, numpy as np, pandas as pd, healpy as hp
sys.path.insert(0, os.path.dirname(__file__))
from merge import merge
from known import known_tracks, match_segment
from footprint import load, region_mask, NSIDE, sgr_B
run, REGION = sys.argv[1], sys.argv[2]
ZTHR = float(sys.argv[3]) if len(sys.argv) > 3 else None
seg = pd.read_parquet(run)
seg["variant"] = seg.key.str.split("_").str[0]; seg["dm"] = seg.key.str.split("_").str[1].astype(float)
T = known_tracks()
F = load(); reg = region_mask(REGION) & F["usable"]

def label(g):
    lab = []
    for _, r in g.iterrows():
        m = match_segment(r.ra1, r.dec1, r.ra2, r.dec2, r.dm, T, tol_deg=1.5, min_frac=0.4)
        lab.append(";".join(f"{a}({b},{c})" for a, b, c in m))
    g["known"] = lab; return g

# segments whose midpoint is no longer usable (footprint changes) are dropped
pm = hp.ang2pix(NSIDE, seg.ra_mid.values, seg.dec_mid.values, lonlat=True, nest=True); seg = seg[reg[pm]]
seg["sgrB"] = sgr_B(seg.ra_mid.values, seg.dec_mid.values)
out = {}
# along-track uniformity (pre-merge): >= 3 of 4 quarters with Z_q >= 1 and no quarter > 50% of the excess
seg = seg[(seg.nq_pos >= 3) & (seg.fmax_q <= 0.5)] if "nq_pos" in seg else seg
for v, s in seg.groupby("variant"):
    s = s[s.Z >= 4.5]
    _, g = merge(s)
    g = label(g); g["sgr_zone"] = np.abs(g.sgrB) < 12; out[v] = g
    print(f"== {v}: {len(s)} segments >= 4.5 -> {len(g)} groups; unknown groups: {(g.known == '').sum()}")
    print("   top unknown Z:", np.round(np.sort(g.Z[g.known == ''].values)[::-1][:15], 2))
    print("   top known:", g[g.known != ""].nlargest(8, "Z")[["Z", "dm", "w", "L", "known"]].to_string(index=False))
# control-based threshold: smallest Z with <= 2 control groups (unknown) above it
ctrl = pd.concat([out[k] for k in out if k != "on"])
cz = np.sort(ctrl.Z[(ctrl.known == "") & ~ctrl.sgr_zone].values)[::-1]
zt = cz[2] + 1e-3 if len(cz) > 2 else 4.5
print("control-derived threshold (<=2 control groups above):", round(zt, 2), " top control Z:", np.round(cz[:8], 2))
if ZTHR is None: ZTHR = zt
on = out["on"]
# contrast veto: best control segment overlapping each on-group (same merge rule, any DM)
from merge import poles
cs = seg[seg.variant != "on"]
Pc = poles(cs); Mc = hp.ang2vec(cs.ra_mid.values, cs.dec_mid.values, lonlat=True)
Po = poles(on); Mo = hp.ang2vec(on.ra_mid.values, on.dec_mid.values, lonlat=True)
zc = []
for i in range(len(on)):
    ok = (np.abs(Pc @ Po[i]) > np.cos(np.radians(10))) & (np.abs(Mc @ Po[i]) < np.sin(np.radians(1.0)))
    ok &= np.degrees(np.arccos(np.clip(Mc @ Mo[i], -1, 1))) < (cs.L.values + on.L.values[i])/2
    zc.append(cs.Z.values[ok].max() if ok.any() else 0.0)
on["Z_ctrl"] = zc; on["contrast"] = on.Z - np.maximum(on.Z_ctrl, 0)
cand = on[(on.Z >= ZTHR) & (on.contrast >= 2.0)].copy()
print(f"\nON groups >= {ZTHR:.2f}: {len(cand)}  (known {sum(cand.known != '')}, unknown {sum(cand.known == '')})")
print(cand.sort_values("Z", ascending=False)[["ra1", "dec1", "ra2", "dec2", "Z", "Z_ctrl", "sgr_zone", "dm", "dms", "w", "L", "n_seg", "known"]].head(40).to_string(index=False))
on.to_csv(run.replace(".parquet", "_on_groups.csv"), index=False); ctrl.to_csv(run.replace(".parquet", "_ctrl_groups.csv"), index=False)
# known recovery: tracks with >=5 deg inside the region footprint at DM 15.75-18.75
print("\nKnown-stream recovery (on-isochrone, any Z >= threshold group matching >=40% within 1.5 deg):")
rows = []
for t in T:
    p = hp.ang2pix(NSIDE, t["ra"], t["dec"], lonlat=True, nest=True)
    inside = reg[p] & (t["dm"] >= 15.75) & (t["dm"] <= 18.75)
    if inside.sum() < 2: continue
    # length inside (approx: count points * median spacing)
    v = t["vec"][inside]
    L = np.degrees(np.sum(np.arccos(np.clip(np.sum(v[1:]*v[:-1], 1), -1, 1))[np.sum(v[1:]*v[:-1], 1) > np.cos(np.radians(1))])) if len(v) > 1 else 0
    if L < 5: continue
    hit = on[(on.Z >= ZTHR) & (on.contrast >= 2.0) & on.known.str.contains(t["name"] + "(", regex=False)]
    best = on[on.known.str.contains(t["name"] + "(", regex=False)].Z.max()
    rows.append(dict(name=t["name"], src=t["src"], L_in=round(L, 1), dm_med=round(float(np.median(t["dm"][inside])), 2),
                     recovered=len(hit) > 0, best_Z=round(float(best), 2) if np.isfinite(best) else None))
R = pd.DataFrame(rows); print(R.to_string(index=False)); R.to_csv(run.replace(".parquet", "_known_recovery.csv"), index=False)
print("recovered", R.recovered.sum(), "of", len(R))
