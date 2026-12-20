"""Gaia DR4 proper-motion stage for merged imaging peaks (or any list of positions).
Usage: python pmstage.py objects.csv out.csv [min_sig] [max_n]
Columns needed: ra, dec, dm, ap (arcmin), sig."""
import sys, os, glob, numpy as np, pandas as pd, healpy as hp, time
sys.path.insert(0, os.path.dirname(__file__))
from iso import FastIso; from gaiapm import gaia_cone, match, aperture_test
from search import sweep_name, SWEEPS, AVAIL
F = FastIso()
_cache = {}
def sweep(n):
    if n not in _cache:
        if len(_cache) > 12: _cache.clear()
        f = f"{SWEEPS}/{n}.parquet"; _cache[n] = pd.read_parquet(f) if os.path.exists(f) else None
    return _cache[n]
def ls_cone(ra, dec, rad):
    names = set()
    for dr in np.linspace(-rad, rad, 5):
        for dd in np.linspace(-rad, rad, 5):
            r = (ra + dr/np.cos(np.radians(dec))) % 360; d = np.clip(dec + dd, -89.9, 89.9)
            names.add(sweep_name(int(np.floor(r/5)*5) % 360, int(np.floor(d/5)*5)))
    if any(n in AVAIL and not os.path.exists(f"{SWEEPS}/{n}.parquet") for n in names): return None
    fr = [s for s in (sweep(n) for n in names) if s is not None]
    if not fr: return None
    d = pd.concat(fr); c = np.cos(np.radians(dec))
    d = d[(np.abs(((d.ra - ra + 180) % 360) - 180)*c < rad) & (np.abs(d.dec - dec) < rad)]
    return d[(d.maskbits & (2 | 2048 | 4096 | 8192)) == 0]
def run_one(ra, dec, dm, ap, gmax=21.8, seed=0):
    r_ap = float(np.clip(2*ap, 3, 12))/60
    R_DATA = 0.8   # Gaia cone radius (deg); comparison apertures must lie inside it
    ls = ls_cone(ra, dec, R_DATA)
    if ls is None or len(ls) < 50: return None
    gr = (ls.g - ls.r).values; sg = 1.0857*np.hypot(1/ls.snr_g.values, 1/ls.snr_r.values)
    m = F.select(ls.g.values, gr, sg, dm) & (ls.g.values < gmax)
    ga = gaia_cone(round(ra, 4), round(dec, 4), R_DATA, dm=dm)
    M = match(ls[m], ga)
    res = aperture_test(M, ra, dec, dm, r_ap, seed=seed, data_radius_deg=R_DATA)
    res.update(r_ap_arcmin=r_ap*60, n_iso=int(m.sum()))
    return res
if __name__ == "__main__":
    O = pd.read_csv(sys.argv[1]); out = sys.argv[2]
    ms = float(sys.argv[3]) if len(sys.argv) > 3 else 0; mx = int(sys.argv[4]) if len(sys.argv) > 4 else 10**9
    O = O[O.sig >= ms].head(mx)
    done = pd.read_csv(out) if os.path.exists(out) else pd.DataFrame()
    rows = done.to_dict("records")
    have = set(zip(done.ra.round(5), done.dec.round(5))) if len(done) else set()
    for f in os.environ.get("MWS_DONE", "").split(","):
        if f and os.path.exists(f):
            x = pd.read_csv(f); have |= set(zip(x.ra.round(5), x.dec.round(5)))
    sh = os.environ.get("MWS_SHARD")
    if sh:
        k, n = map(int, sh.split("/")); O = O.iloc[k::n]
    for i, o in O.iterrows():
        if (round(o.ra, 5), round(o.dec, 5)) in have: continue
        t = time.time()
        try: r = run_one(o.ra, o.dec, o.dm, o.ap)
        except Exception as e: print("ERR", o.ra, o.dec, e, flush=True); continue
        if r is None: continue
        r.pop("reflex"); rows.append({**o.to_dict(), **r})
        print(f"{o.ra:.4f} {o.dec:+.4f} sig {o.sig:.1f} dm {o.dm} nsel {r['n_sel']} ({r['sel_med']:.0f}) ngrp {r['n_grp']} ({r['grp_med']:.0f}) p {r['p_sel']:.3f} {r['p_grp']:.3f} {time.time()-t:.0f}s", flush=True)
        if len(rows) % 10 == 0: pd.DataFrame(rows).to_csv(out, index=False)
    pd.DataFrame(rows).to_csv(out, index=False)
