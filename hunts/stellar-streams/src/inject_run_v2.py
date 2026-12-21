"""Injection-recovery for the v2 weighted search (development region), mirroring v1's inject_run.py:
random great-circle segment (midpoint in usable dev footprint, >= 3 deg from known tracks), L 8/16 deg, Gaussian
sigma 0.1/0.25/0.5 deg, DM U(16.25, 18.75), mu_V U(32, 36.5) (or MU_LO/MU_HI), MIST+Kroupa stars with photometric
errors from local depth. Injected stars get the same weights as real ones (filter weight, or template weight if they fail
every on window); they are assumed to pass the Gaia cleaning (a stream at DM moves like a halo star at DM).
Recovered: with injection some segment (after the quarter test) with Z >= ZTHR matches >= 40% of the injected track
within 1 deg, Z_on - max(Z_red, 0) >= 2, and the same patch without injection has no such segment ('pre-existing').
MODE=h runs v1's hard-cut statistic on the same maps for comparison.
Usage: inject_run_v2.py OUT.csv NTRIALS SEED ZTHR"""
import sys, os, numpy as np, pandas as pd, healpy as hp
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from finder import Patch, scan, endpoints, untangent, NSIDE
from finder_v2 import scan_w
from footprint import load, region_mask
from known import known_tracks, gc_points
from mf import Weights, DMS, G_BRIGHT, G_FAINT
from popsynth import SSP
from inject import positions, gc_frame
OUT, NT, SEED, ZTHR = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
MODE = os.environ.get("MODE", "w")
# post-freeze diagnostic (CHANGELOG 2026-12-21): CTRL_ALL_DM=1 scans the control filters at every DM, as the
# evaluation's contrast veto does (max control Z over all DMs), instead of only the DM nearest the injection
CTRL_ALL_DM = bool(int(os.environ.get("CTRL_ALL_DM", "0")))
MU_LO, MU_HI = float(os.environ.get("MU_LO", 32.0)), float(os.environ.get("MU_HI", 36.5))
PARAMS = dict(widths=(0.25, 0.6), lengths=(8.0, 16.0), zmin=4.0)
F = load("/tmp/streams/data/maps/v2/maps_v2.npz"); reg = region_mask("dev") & F["usable"]
T = known_tracks(); Tv = np.vstack([t["vec"] for t in T]); upix = np.nonzero(reg)[0]
W = Weights(); ssp = SSP()

def stars(r1, d1, r2, d2, sig, dm, mu, rng):
    _, _, _, L = gc_frame(r1, d1, r2, d2)
    Vtot = -2.5*np.log10(10**(-0.4*mu) * (L*3600 * 2.355*sig*3600) / 0.761)
    n = ssp.n_stars_for_MV(Vtot - dm, rng); G, R = ssp.draw(n, rng)
    k = G + dm < G_FAINT + 1.0; G, R = G[k], R[k]
    ra, dec, _ = positions(r1, d1, r2, d2, sig, len(G), rng)
    p = hp.ang2pix(NSIDE, ra, dec, lonlat=True, nest=True); dg, dr = F["depth_g"][p], F["depth_r"][p]
    g0, r0 = G + dm, R + dm; sng = 5*10**(-0.4*(g0 - dg)); snr = 5*10**(-0.4*(r0 - dr))
    ge, re = 1.0857/sng, 1.0857/snr
    g = g0 + rng.normal(0, 1, len(g0))*ge; r = r0 + rng.normal(0, 1, len(r0))*re
    ok = (sng > 3) & (snr > 3) & (dg > 0) & (g > G_BRIGHT) & (g < G_FAINT)
    return p[ok], g[ok], (g - r)[ok], np.hypot(ge, re)[ok], n

def trial(i):
    rng = np.random.default_rng(SEED*100000 + i)
    while True:
        p = rng.choice(upix); ra0, dec0 = hp.pix2ang(NSIDE, p, nest=True, lonlat=True)
        if np.max(Tv @ hp.ang2vec(ra0, dec0, lonlat=True)) < np.cos(np.radians(3)): break
    L = rng.choice([8.0, 16.0]); sig = rng.choice([0.1, 0.25, 0.5]); dm = rng.uniform(16.25, 18.75)
    mu = rng.uniform(MU_LO, MU_HI); pa = rng.uniform(0, 180); t = np.radians(pa)
    (r1, d1) = untangent(-L/2*np.sin(t), -L/2*np.cos(t), ra0, dec0); (r2, d2) = untangent(L/2*np.sin(t), L/2*np.cos(t), ra0, dec0)
    pix, g, gr, s, nstar = stars(r1, d1, r2, d2, sig, dm, mu, rng)
    dmg = min(DMS, key=lambda x: abs(x - dm))
    anyon = np.zeros(len(g), bool)
    for dd in DMS: anyon |= W.sel["on"].select(g, gr, s, dd)
    P = Patch(ra0, dec0, 12.0); U = F["usable"][P.pix]; Uf = U.astype(float)
    pos = np.searchsorted(P.pix, pix); inP = (pos < len(P.pix)) & (P.pix[np.minimum(pos, len(P.pix)-1)] == pix)
    def add(base, x):
        out = base.copy(); np.add.at(out, pos[inP], x[inP]); return out * Uf
    tv = hp.ang2vec(*gc_points(r1, d1, r2, d2, 0.25), lonlat=True)
    res = dict(trial=i, ra1=r1, dec1=d1, ra2=r2, dec2=d2, L=L, sigma=sig, dm=dm, muV=mu, n_stars=nstar, n_det=len(g))
    best = {}
    jobs = [("on", dmg)] + [(k, dd) for k in ("red1", "red2") for dd in (DMS if CTRL_ALL_DM else [dmg])]
    for k, dd_ in jobs:
        key = f"{k}_{dd_:.1f}"
        if MODE == "w":
            w = W.w(k, g, gr, s, dd_); tt = np.where(anyon, 0.0, W.v_of(key, g))
            base = [F[x + key][P.pix].astype(float) for x in ("W_", "W2_", "T_", "T2_")]
            inj = [add(base[0], w), add(base[1], w*w), add(base[2], tt), add(base[3], tt*tt)]
            pre = [b * Uf for b in base]
            run = lambda m: scan_w(P, *m, U, **PARAMS)
        else:
            h = W.sel[k].select(g, gr, s, dd_).astype(float)
            base = [F["H_" + key][P.pix].astype(float), F["Hcomp"][P.pix].astype(float)]
            inj = [add(base[0], h), add(base[1], (~anyon).astype(float))]; pre = [b * Uf for b in base]
            run = lambda m: scan(P, m[0], m[1], U, template=True, **PARAMS)
        for tag, M in ([("inj", inj), ("pre", pre)] if k == "on" else [("inj", inj)]):
            sg = run(M); sg = sg[(sg["nq_pos"] >= 3) & (sg["fmax_q"] <= 0.5)] if len(sg) else sg
            zb = -99
            if len(sg):
                (a1, b1), _, (a2, b2) = endpoints(P, sg)
                for j in np.argsort(-sg["Z"])[:200]:
                    sv = hp.ang2vec(*gc_points(a1[j], b1[j], a2[j], b2[j], 0.5), lonlat=True)
                    if np.mean(np.max(sv @ tv.T, 1) > np.cos(np.radians(1.0))) >= 0.4: zb = max(zb, float(sg["Z"][j]))
            best[(k, tag)] = max(best.get((k, tag), -99), zb)
    res.update(Z_on=best[("on", "inj")], Z_pre=best[("on", "pre")], Z_red=max(best[("red1", "inj")], best[("red2", "inj")]))
    res["recovered"] = (res["Z_on"] >= ZTHR) and (res["Z_on"] - max(res["Z_red"], 0) >= 2.0) and (res["Z_pre"] < ZTHR)
    return res

if __name__ == "__main__":
    with Pool(int(os.environ.get("NPROC", 4))) as pool: rows = list(pool.imap_unordered(trial, range(NT)))
    pd.DataFrame(rows).to_csv(OUT, index=False); print("done", len(rows))
