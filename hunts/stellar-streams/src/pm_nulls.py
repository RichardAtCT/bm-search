"""Exploratory: PM-shifted null distribution for the Gaia-PM-cleaned track fit (12 shifts, 1.5 and 2.25 mas/yr, 6 angles)."""
import sys, json, numpy as np, pandas as pd
exec(open("/tmp/streams/src/pm_track.py").read().split("res = {")[0])
out = []
for r in (1.5, 2.25):
    for ang in np.arange(0, 360, 60) + (30 if r > 2 else 0):
        dx, dy = r*np.cos(np.radians(ang)), r*np.sin(np.radians(ang))
        dpm = np.hypot(G.pmra - (pmra_t[idx] + dx), G.pmdec - (pmde_t[idx] + dy))
        for filt in ["on", "red1"]:
            sel = M[filt].values & (dpm**2 < 0.5**2 + (2*spm)**2)
            n = np.histogram(M.phi2[sel], edges)[0].astype(float)
            A, sA, Z, _ = gauss_fit(x[good], n[good], e[good], sig)
            out.append(dict(r=r, ang=float(ang), filt=filt, n=int(sel.sum()), A=float(A), sA=float(sA), Z=float(Z)))
d = pd.DataFrame(out); print(d.round(2).to_string()); d.to_csv(f"/tmp/streams/runs/targets/{name}_pmnulls.csv", index=False)
print("on-filter nulls: max Z", d[d.filt == "on"].Z.max().round(2), " n(Z>=4.35)", int((d[d.filt == "on"].Z >= 4.35).sum()), " std Z", d[d.filt == "on"].Z.std().round(2))
