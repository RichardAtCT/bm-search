"""Injection campaign over finished sky. Writes out/injections.csv (appends)."""
import sys, os, glob, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from inject import inject_and_measure
from pmstage import ls_cone
OUT = "/tmp/mws/out/injections.csv"
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
N = int(sys.argv[2]) if len(sys.argv) > 2 else 300
done = [int(os.path.basename(f)[3:-5]) for f in glob.glob("/tmp/mws/out/peaks/p8_*.json")]
import healpy as hp
K = pd.read_csv("/tmp/mws/known_lvdb.csv")
rows = []
for i in range(N):
    p8 = rng.choice(done)
    # random point inside the patch
    while True:
        ra, dec = hp.pix2ang(8, p8, nest=True, lonlat=True)
        ra += rng.uniform(-4, 4)/np.cos(np.radians(dec)); dec += rng.uniform(-4, 4)
        if hp.ang2pix(8, ra, dec, lonlat=True, nest=True) == p8: break
    c = np.cos(np.radians(dec))
    if (np.hypot((K.ra - ra)*c, K.dec - dec) < 1.0).any(): continue
    st = ls_cone(ra, dec, 1.6)
    if st is None or len(st) < 1000: continue
    Mv = rng.uniform(-6, 0); logrh = rng.uniform(np.log10(3), np.log10(300)); dm = rng.uniform(16.5, 22.5)
    try: s, arg, ndet, nbright = inject_and_measure(st, ra, dec, dm, Mv, 10**logrh, rng)
    except Exception as e: print("err", e); continue
    rows.append(dict(ra=ra, dec=dec, Mv=Mv, rh_pc=10**logrh, dm=dm, sig=s, ndet=ndet, nbright=nbright))
    if len(rows) % 20 == 0:
        pd.DataFrame(rows).to_csv(OUT, mode="a", header=not os.path.exists(OUT), index=False); rows = []; print(i, flush=True)
if rows: pd.DataFrame(rows).to_csv(OUT, mode="a", header=not os.path.exists(OUT), index=False)
