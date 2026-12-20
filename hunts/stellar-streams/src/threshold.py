"""Step B of the preregistration: Z_thr from the held-out control-filter run only.
Z_thr = smallest Z such that (unknown, non-Sgr-zone control groups above Z_thr)/2 <= 3."""
import sys, os, numpy as np, pandas as pd, healpy as hp, json
sys.path.insert(0, os.path.dirname(__file__))
from merge import merge
from known import known_tracks, match_segment
from footprint import load, region_mask, NSIDE, sgr_B
seg = pd.read_parquet(sys.argv[1]); REGION = sys.argv[2]
seg["variant"] = seg.key.str.split("_").str[0]; seg["dm"] = seg.key.str.split("_").str[1].astype(float)
assert set(seg.variant) <= {"red1", "red2"}, "control-only run expected"
F = load(); reg = region_mask(REGION) & F["usable"]
pm = hp.ang2pix(NSIDE, seg.ra_mid.values, seg.dec_mid.values, lonlat=True, nest=True); seg = seg[reg[pm]]
seg = seg[(seg.nq_pos >= 3) & (seg.fmax_q <= 0.5) & (seg.Z >= 4.5)]
T = known_tracks(); gs = []
for v, s in seg.groupby("variant"):
    _, g = merge(s)
    g["known"] = [";".join(f"{a}" for a, b, c in match_segment(r.ra1, r.dec1, r.ra2, r.dec2, r.dm, T, tol_deg=1.5, min_frac=0.4)) for _, r in g.iterrows()]
    g["sgr_zone"] = np.abs(sgr_B(g.ra_mid.values, g.dec_mid.values)) < 12; g["variant"] = v; gs.append(g)
G = pd.concat(gs); G.to_csv(sys.argv[1].replace(".parquet", "_groups.csv"), index=False)
z = np.sort(G.Z[(G.known == "") & ~G.sgr_zone].values)[::-1]
# need count(z > thr) <= 6  ->  thr just above the 7th largest
zt = float(z[6] + 1e-3) if len(z) > 6 else 4.5
area = reg.sum()*hp.nside2pixarea(NSIDE, degrees=True)
out = dict(Z_thr=round(zt, 3), area_deg2=round(float(area)), n_ctrl_groups=int(len(G)), top_ctrl_Z=[round(float(x), 2) for x in z[:12]],
           n_ctrl_known=int((G.known != "").sum()), n_ctrl_sgr=int(G.sgr_zone.sum()))
print(json.dumps(out, indent=1)); json.dump(out, open(sys.argv[1].replace(".parquet", "_threshold.json"), "w"), indent=1)
