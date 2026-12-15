"""Classify Gaia-stage passes into explained / diffuse-structure / unexplained leads (rules written before looking at images)."""
import pandas as pd, numpy as np
from astropy.coordinates import SkyCoord; import astropy.units as u
v = pd.read_csv("out/vet.csv")
k = pd.read_csv("known_lvdb.csv")
gc = k[k.cls.str.contains("harris", na=False)] if k.cls.str.contains("harris", na=False).any() else None
H = pd.read_csv("ext/lvdb/repo/data/gc_harris.csv")
Hc = SkyCoord(H.ra.values*u.deg, H.dec.values*u.deg)
c = SkyCoord(v.ra.values*u.deg, v.dec.values*u.deg)
v["l"] = c.galactic.l.deg; v["b"] = c.galactic.b.deg
why = []
for i, r in v.iterrows():
    w = []
    sep = c[i].separation(Hc).deg
    near = (sep < 5) & (np.abs(H.distance_modulus.values - r.dm) < 1.0)
    if near.any(): w.append("near GC " + str(H.key.values[near][0]))
    if isinstance(r.stream, str) and r.stream: w.append("stream " + r.stream.split(";")[0].split(".")[1])
    if isinstance(r.big_gal, str) and r.big_gal and r.big_gal != "ERR": w.append("large galaxy")
    s = str(r.simbad)
    if "GlC" in s or "Gl?" in s: w.append("extragalactic GC system")
    if "ClG" in s or "GrG" in s or "GiC" in s: w.append("galaxy cluster/group (SIMBAD)")
    if isinstance(r.gal_clusters, str) and r.gal_clusters and "ERR" not in r.gal_clusters: w.append("galaxy cluster cat " + r.gal_clusters)
    # large diffuse structures seen as runs of 12' passes (fixed sky boxes, listed in the write-up)
    if (r.ra > 280) and (r.ra < 325) and (r.dec < 0) and (r.dec > -40) and r.dm <= 18.5: w.append("Sgr / Hercules-Aquila region")
    if (r.ra > 55) and (r.ra < 95) and (r.b < -10) and (r.b > -35) and r.dm <= 19: w.append("anticentre disc structure (Monoceros/TriAnd/ACS)")
    if np.hypot((r.ra - 24.0)*np.cos(np.radians(r.dec)), r.dec + 73.0) < 18 or np.hypot((r.ra - 80.9)*np.cos(np.radians(r.dec)), r.dec + 69.75) < 20: w.append("Magellanic periphery")
    why.append("; ".join(w))
v["explanation"] = why
v["tier"] = np.where(v.explanation != "", "explained", np.where(v.ap < 12, "compact lead", "wide unexplained"))
v.to_csv("out/passes_classified.csv", index=False)
print(v.tier.value_counts()); print(pd.crosstab(v.tier, pd.cut(v.b.abs(), [0, 20, 25, 30, 90])))
print(v[v.tier == "compact lead"].sort_values("sig", ascending=False)[["ra", "dec", "l", "b", "dm", "ap", "sig", "n_sel", "n_grp", "p_sel", "p_grp", "simbad"]].to_string())
