"""Targeted DR11 test of a claimed stream track (Serpens-24, CorBor-Serpens).
Stars from the reduced sweeps near the track; per star: phi1 (along track, deg), phi2 (signed offset), local DM
from the track. Matched-filter selection at the local DM (on-isochrone and the two red controls).
Counts in phi2 bins are divided by the usable-area of each bin (from the randoms coverage map), so masked
regions (Pal 5 and its tails, globular clusters, bright stars) do not bias the profile.
Fit: n(phi2) = a + b*phi2 + c*phi2^2 + A*Gauss(phi2; 0, sigma) over |phi2| <= 8 deg, Poisson likelihood."""
import sys, os, glob, re, json, numpy as np, pandas as pd, healpy as hp
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(__file__))
from iso import FastIso
from build_maps import G_BRIGHT, G_FAINT, MASK
NSIDE = 512

def track_frame(tra, tdec, step=0.05):
    """Densified track polyline as unit vectors with cumulative arc length."""
    v = hp.ang2vec(tra, tdec, lonlat=True)
    keep = np.r_[True, np.sum(v[1:]*v[:-1], 1) < np.cos(np.radians(1e-4))]; v = v[keep]
    pts = [v[0]]
    for a, b in zip(v[:-1], v[1:]):
        om = np.arccos(np.clip(a @ b, -1, 1)); n = max(1, int(np.degrees(om)/step))
        for t in np.linspace(0, 1, n + 1)[1:]:
            w = (np.sin((1-t)*om)*a + np.sin(t*om)*b)/np.sin(om); pts.append(w)
    P = np.array(pts); s = np.r_[0, np.cumsum(np.degrees(np.arccos(np.clip(np.sum(P[1:]*P[:-1], 1), -1, 1))))]
    return P, s

def to_stream(ra, dec, P, s, maxsep=10):
    v = hp.ang2vec(ra, dec, lonlat=True)
    out1 = np.full(len(ra), np.nan); out2 = np.full(len(ra), np.nan); idx = np.zeros(len(ra), int)
    for i0 in range(0, len(ra), 200000):
        vv = v[i0:i0+200000]; c = vv @ P.T; j = np.argmax(c, 1)
        sep = np.degrees(np.arccos(np.clip(c[np.arange(len(j)), j], -1, 1)))
        # sign: side of the local track direction
        jn = np.clip(j + 1, 0, len(P) - 1); jp = np.clip(j - 1, 0, len(P) - 1)
        tdir = P[jn] - P[jp]; nrm = np.cross(P[j], tdir)
        sgn = np.sign(np.sum(vv * nrm, 1))
        ok = (sep < maxsep) & (j > 0) & (j < len(P) - 1)
        out1[i0:i0+len(j)] = np.where(ok, s[j], np.nan); out2[i0:i0+len(j)] = np.where(ok, sgn*sep, np.nan); idx[i0:i0+len(j)] = j
    return out1, out2, idx

def sweeps_for(ramin, ramax, decmin, decmax):
    fs = []
    for f in glob.glob("/tmp/streams/data/sweeps/*.parquet"):
        m = re.search(r"sweep-(\d{3})([mp])(\d{3})-(\d{3})([mp])(\d{3})", f)
        r0, r1 = int(m[1]), int(m[4]); d0 = int(m[3])*(-1 if m[2]=="m" else 1); d1 = int(m[6])*(-1 if m[5]=="m" else 1)
        if r1 > ramin and r0 < ramax and d1 > decmin and d0 < decmax: fs.append(f)
    return fs

def gauss_fit(x, n, expo, sigma):
    """Poisson fit of counts n in bins centred x with exposure expo (area). Returns A (stars per unit area*deg at peak
    integrated over phi2 -> total stars) and error, plus background-only and full log-likelihoods."""
    g = np.exp(-0.5*(x/sigma)**2)/np.sqrt(2*np.pi)/sigma
    def nll(p, withA=True):
        a, b, c, A = p if withA else (*p, 0.0)
        mu = expo*(a + b*x + c*x**2 + A*g)
        if np.any(mu <= 0): return 1e12
        return np.sum(mu - n*np.log(mu))
    a0 = n.sum()/expo.sum()
    r1 = minimize(nll, [a0, 0, 0, 0], method="Nelder-Mead", options=dict(maxiter=20000, xatol=1e-6, fatol=1e-6))
    r0 = minimize(lambda p: nll(p, False), [a0, 0, 0], method="Nelder-Mead", options=dict(maxiter=20000))
    # error on A from profile curvature
    A = r1.x[3]; h = max(abs(A)*0.05, a0*0.05)
    f = lambda AA: minimize(lambda p: nll([*p, AA]), r1.x[:3], method="Nelder-Mead").fun
    curv = (f(A + h) - 2*r1.fun + f(A - h))/h**2
    sA = 1/np.sqrt(curv) if curv > 0 else np.nan
    dl = r0.fun - r1.fun
    return A, sA, np.sign(A)*np.sqrt(max(2*dl, 0)), r1.x

def run(name, tra, tdec, tdm, sigma, phi1_range, masks, outdir, extra_sigmas=()):
    P, s = track_frame(tra, tdec)
    dmP = np.interp(np.arange(len(P)), np.linspace(0, len(P)-1, len(tdm)), tdm)
    fs = sweeps_for(min(tra)-12, max(tra)+12, min(tdec)-12, max(tdec)+12)
    sel = {k: FastIso(colour_shift=v) for k, v in {"on": 0.0, "red1": 0.2, "red2": 0.35}.items()}
    rows = []
    for f in fs:
        d = pd.read_parquet(f, columns=["ra", "dec", "g", "r", "gerr", "rerr", "maskbits"])
        d = d[((d.maskbits & MASK) == 0) & (d.g > G_BRIGHT) & (d.g < G_FAINT)]
        p1, p2, j = to_stream(d.ra.values, d.dec.values, P, s)
        ok = np.isfinite(p1) & (np.abs(p2) <= 8.5)
        d = d[ok]; p1, p2, j = p1[ok], p2[ok], j[ok]
        if len(d) == 0: continue
        gr = (d.g - d.r).values; sg = np.hypot(d.gerr, d.rerr).values; dm = dmP[j]
        flags = {k: S.select(d.g.values, gr, sg, dm) for k, S in sel.items()}
        rows.append(pd.DataFrame(dict(ra=d.ra.values, dec=d.dec.values, g=d.g.values, gr=gr, phi1=p1, phi2=p2, dm=dm, **flags)))
    st = pd.concat(rows, ignore_index=True)
    # coverage: usable pixels near the track
    F = np.load("/tmp/streams/data/maps/maps_n512.npz")
    cov = F["cov"].copy(); usable = (cov >= 0.3) & (F["depth_g"] >= 24.0) & (F["depth_r"] >= 23.5)
    vec = None
    for _, m in masks.iterrows():
        pp = hp.query_disc(NSIDE, hp.ang2vec(m.ra, m.dec, lonlat=True), np.radians(m.radius_deg), nest=True); usable[pp] = False
    pix_st = hp.ang2pix(NSIDE, st.ra.values, st.dec.values, lonlat=True, nest=True)
    st = st[usable[pix_st]]; pix_st = pix_st[usable[pix_st]]
    # pixel phi1/phi2 for exposure
    lo, hi = phi1_range
    ctr = hp.ang2vec(np.mean(tra), np.mean(tdec), lonlat=True)
    rad = np.radians(max(s[-1]/2 + 12, 15))
    pp = hp.query_disc(NSIDE, ctr, rad, nest=True)
    pr, pd_ = hp.pix2ang(NSIDE, pp, nest=True, lonlat=True)
    q1, q2, _ = to_stream(pr, pd_, P, s)
    area = hp.nside2pixarea(NSIDE, degrees=True)
    okp = np.isfinite(q1) & (q1 >= lo) & (q1 <= hi) & usable[pp]
    edges = np.arange(-8.0, 8.01, 0.25); x = 0.5*(edges[1:] + edges[:-1])
    expo = np.histogram(q2[okp], edges, weights=cov[pp][okp]*area)[0]
    st = st[(st.phi1 >= lo) & (st.phi1 <= hi)]
    res = dict(name=name, phi1_range=[lo, hi], track_length_deg=float(s[-1]), sigma_phi2=sigma, n_stars=int(len(st)))
    prof = dict(x=x.tolist(), expo=expo.tolist())
    for k in ["on", "red1", "red2"]:
        n = np.histogram(st.phi2[st[k]], edges)[0].astype(float)
        good = expo > 0.3*np.median(expo)
        A, sA, Z, pars = gauss_fit(x[good], n[good], expo[good], sigma)
        res[k] = dict(A_stars=float(A), A_err=float(sA), Z=float(Z), bg_density=float(pars[0]))
        for s2 in extra_sigmas:
            A2, sA2, Z2, _ = gauss_fit(x[good], n[good], expo[good], s2)
            res[k][f"sigma_{s2}"] = dict(A_stars=float(A2), A_err=float(sA2), Z=float(Z2))
        prof[k] = n.tolist()
    os.makedirs(outdir, exist_ok=True)
    json.dump(res, open(f"{outdir}/{name}_result.json", "w"), indent=1)
    json.dump(prof, open(f"{outdir}/{name}_profile.json", "w"))
    st.to_parquet(f"{outdir}/{name}_stars.parquet")
    return res, prof, st
