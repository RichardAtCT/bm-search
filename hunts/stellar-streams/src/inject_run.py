"""Injection-recovery on the development region.
For each trial: random great-circle segment (midpoint in usable dev footprint, >= 3 deg from known tracks),
length L_inj, Gaussian width sigma, distance modulus dm, surface brightness muV. Injected stars are added
to N for the on-isochrone map at every DM (and the red controls); E is unchanged. The patch around the
midpoint is scanned with and without the injection at the DM grid value nearest to dm and at +-0.5.
Recovered if, with injection, some segment with Z >= ZTHR matches >= 40% of the injected track within
1 deg, and passes the contrast veto against the red controls; trials where the same holds without
injection are flagged 'pre-existing'.
Usage: inject_run.py OUT.csv NTRIALS SEED ZTHR"""
import sys, os, numpy as np, pandas as pd, healpy as hp
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from finder import Patch, scan, endpoints, background, NSIDE
from footprint import load, region_mask
from inject import stream_stars, injected_counts, positions
from known import known_tracks, match_segment, gc_points
OUT, NT, SEED, ZTHR = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
PARAMS = dict(widths=(0.25, 0.6), lengths=(8.0, 16.0), zmin=4.0)
F = load(); reg = region_mask("dev") & F["usable"]
SYS = {k: F[k] for k in ["depth_g", "depth_r", "ebv", "psf_g", "psf_r"] if k in F}
DMS = [16.0, 16.5, 17.0, 17.5, 18.0, 18.5]
# expectation: counted template of stars that fail every on-isochrone selection (as in run_search TEMPLATE=comp)
T = known_tracks(); Tv = np.vstack([t["vec"] for t in T])
upix = np.nonzero(reg)[0]

def trial(i):
    rng = np.random.default_rng(SEED*100000 + i)
    while True:
        p = rng.choice(upix); ra0, dec0 = hp.pix2ang(NSIDE, p, nest=True, lonlat=True)
        if np.max(Tv @ hp.ang2vec(ra0, dec0, lonlat=True)) < np.cos(np.radians(3)): break
    L = rng.choice([8.0, 16.0]); sig = rng.choice([0.1, 0.25, 0.5]); dm = rng.uniform(16.25, 18.75)
    mu = rng.uniform(32.0, 36.5); pa = rng.uniform(0, 180)
    # endpoints: along position angle pa through the midpoint
    from finder import untangent
    t = np.radians(pa); (r1, d1) = untangent(-L/2*np.sin(t), -L/2*np.cos(t), ra0, dec0); (r2, d2) = untangent(L/2*np.sin(t), L/2*np.cos(t), ra0, dec0)
    ra, dec, g, r, ge, re, nstar = stream_stars(r1, d1, r2, d2, sig, dm, mu, F["depth_g"], F["depth_r"], rng)
    inj = injected_counts(ra, dec, g, r, ge, re)
    dmg = min(DMS, key=lambda x: abs(x - dm))
    P = Patch(ra0, dec0, 12.0); U = F["usable"][P.pix]
    res = dict(trial=i, ra1=r1, dec1=d1, ra2=r2, dec2=d2, L=L, sigma=sig, dm=dm, muV=mu, n_stars=nstar, n_det=len(ra))
    best = {}
    for k in ["on", "red1", "red2"]:
        for dd in [dmg]:
            key = f"{k}_{dd:.1f}"
            N0 = F["n_" + key][P.pix].astype(float) * U
            E0 = F["n_comp"][P.pix].astype(float) * U
            def add(base, kk):
                out = base.copy(); u, c = inj[kk]; m = np.isin(P.pix, u)
                if m.any():
                    lut = dict(zip(u, c)); out[m] += np.array([lut[x] for x in P.pix[m]]) * U[m]
                return out
            Ninj = add(N0, key); Einj = add(E0, "comp")
            for tag, NN, EE in [("inj", Ninj, Einj), ("pre", N0, E0)] if k == "on" else [("inj", Ninj, Einj)]:
                s = scan(P, NN, EE, U, template=True, **PARAMS)
                s = s[(s["nq_pos"] >= 3) & (s["fmax_q"] <= 0.5)]
                if len(s) == 0: continue
                (a1, b1), (am, bm), (a2, b2) = endpoints(P, s)
                tv = gc_points(r1, d1, r2, d2, 0.25); tv = hp.ang2vec(*tv, lonlat=True)
                zbest = -99
                for j in np.argsort(-s["Z"])[:200]:
                    sv = hp.ang2vec(*gc_points(a1[j], b1[j], a2[j], b2[j], 0.5), lonlat=True)
                    frac = np.mean(np.max(sv @ tv.T, 1) > np.cos(np.radians(1.0)))
                    if frac >= 0.4: zbest = max(zbest, float(s["Z"][j]))
                best[(k, tag)] = max(best.get((k, tag), -99), zbest)
    res.update(Z_on=best.get(("on", "inj"), -99), Z_pre=best.get(("on", "pre"), -99),
               Z_red=max(best.get(("red1", "inj"), -99), best.get(("red2", "inj"), -99)))
    res["recovered"] = (res["Z_on"] >= ZTHR) and (res["Z_on"] - max(res["Z_red"], 0) >= 2.0) and (res["Z_pre"] < ZTHR)
    return res

if __name__ == "__main__":
    with Pool(4) as pool: rows = list(pool.imap_unordered(trial, range(NT)))
    pd.DataFrame(rows).to_csv(OUT, index=False); print("done", len(rows))
