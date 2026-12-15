"""SFD E(B-V) at a position vs 8 points at 0.4 deg (IRSA DUST service): flags dust-window overdensities."""
import sys, re, requests, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
def sfd(ra, dec):
    for _ in range(4):
        try:
            t = requests.get("https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust", params={"locstr": f"{ra:.5f} {dec:.5f} equ j2000", "regSize": 2.0}, timeout=60).text
            return float(re.search(r"<refPixelValueSFD>\s*([\d.]+)", t).group(1))
        except Exception: pass
    return np.nan
def check(ra, dec, rad=0.4):
    pts = [(ra, dec)] + [((ra + rad*np.cos(t)/np.cos(np.radians(dec))) % 360, dec + rad*np.sin(t)) for t in np.radians(np.arange(0, 360, 45))]
    with ThreadPoolExecutor(9) as ex: v = list(ex.map(lambda p: sfd(*p), pts))
    return v[0], np.nanmean(v[1:]), np.nanstd(v[1:])
if __name__ == "__main__":
    P = pd.read_csv(sys.argv[1]); out = []
    for _, r in P.iterrows():
        c, m, s = check(r.ra, r.dec); out.append((c, m, s)); print(f"{r.ra:.3f} {r.dec:+.3f} E0 {c:.3f} ring {m:.3f}+-{s:.3f}", flush=True)
    P["ebv_c"], P["ebv_ring"], P["ebv_ring_sd"] = zip(*out); P.to_csv(sys.argv[2], index=False)
