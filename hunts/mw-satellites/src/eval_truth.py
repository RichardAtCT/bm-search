"""Recovery of known systems: for each truth object in searched patches, best merged object within
max(0.1 deg, 1.0 r_h). Recovered if sig >= threshold."""
import sys, os, glob, numpy as np, pandas as pd, healpy as hp
OUT = os.environ.get("MWS_OUT", "/tmp/mws/out")
thr = float(sys.argv[1]) if len(sys.argv) > 1 else 6.0
T = pd.read_csv("/tmp/mws/truth_in_footprint.csv")
done = set(int(os.path.basename(f)[3:-5]) for f in glob.glob(f"{OUT}/peaks/p8_*.json"))
T = T[T.p8.isin(done)].copy()
O = pd.read_csv(f"{OUT}/objects.csv")
def sep(r1, d1, r2, d2):
    r1, d1, r2, d2 = map(np.radians, (r1, d1, r2, d2))
    return np.degrees(np.arccos(np.clip(np.sin(d1)*np.sin(d2)+np.cos(d1)*np.cos(d2)*np.cos(r1-r2), -1, 1)))
rows = []
for _, t in T.iterrows():
    rad = max(0.1, (t.rhalf if np.isfinite(t.rhalf) else 1)/60)
    s = sep(t.ra, t.dec, O.ra.values, O.dec.values); k = np.nonzero(s < rad)[0]
    if len(k): b = O.iloc[k[np.argmax(O.sig.values[k])]]; rows.append(dict(key=t.key, cls=t.cls, dm_true=t.distance_modulus, M_V=t.M_V, rhalf=t.rhalf, sig=b.sig, dm=b.dm, ap=b.ap, sep_arcmin=s[k].min()*60))
    else: rows.append(dict(key=t.key, cls=t.cls, dm_true=t.distance_modulus, M_V=t.M_V, rhalf=t.rhalf, sig=np.nan))
R = pd.DataFrame(rows, columns=["key","cls","dm_true","M_V","rhalf","sig","dm","ap","sep_arcmin"]); R["rec"] = R.sig >= thr
R.to_csv(f"{OUT}/truth_recovery.csv", index=False)
print(R.sort_values("M_V").to_string()); print(f"recovered {R.rec.sum()}/{len(R)} at sig>={thr}")
