"""Weighted strip finder for the v2 search: same geometry, trial strips, side bands, quarter test and output as
finder.scan (v1), but on weighted maps. With W, W2 the filter weight sum and sum of squares, T, T2 the same for the
weighted template, per strip:  r = W_side / T_side,  mu = r T_on,
  Z = (W_on - mu) / sqrt(W2_on + (T_on/T_side)^2 W2_side + r^2 T2_on + (r T_on/T_side)^2 T2_side)
(delta-method variance of W_on - W_side T_on / T_side for independent compound-Poisson sums). With unit weights this
is v1's template statistic except that v1 used the null expectation mu in place of the observed W_on in the first term.
Quarters: Z_q = (W_q - r T_q) / sqrt(W2_q + r^2 T2_q)."""
import numpy as np, healpy as hp
from scipy import ndimage
from finder import Patch, boxsum, endpoints, NSIDE, CELL

def scan_w(patch, Wm, W2m, Tm, T2m, U, widths=(0.25, 0.6), lengths=(8.0, 16.0), angles=None, zmin=4.0):
    if angles is None: angles = np.arange(0, 180, 2.0)
    nb, h = patch.nb, patch.h
    out = []; allp = np.ones_like(Wm)
    for th in angles:
        t = np.radians(th)
        u = patch.x*np.cos(t) + patch.y*np.sin(t); v = -patch.x*np.sin(t) + patch.y*np.cos(t)
        iu = np.floor((u + h)/CELL).astype(int); iv = np.floor((v + h)/CELL).astype(int)
        idx = iv*nb + iu
        G = lambda w: np.bincount(idx, weights=w, minlength=nb*nb).reshape(nb, nb)
        gW, gW2, gT, gT2, gU = G(Wm), G(W2m), G(Tm), G(T2m), G(U.astype(float))
        for w in widths:
            nw = max(1, int(round(w/CELL))); gap = max(1, nw//2); off = nw + gap
            xs = lambda A: boxsum(A, nw, 1)
            sd = lambda A: np.roll(A, off, 1) + np.roll(A, -off, 1)
            Won, W2on, Ton, T2on, Uon = xs(gW), xs(gW2), xs(gT), xs(gT2), xs(gU)
            Wsd, W2sd, Tsd, T2sd, Usd = sd(Won), sd(W2on), sd(Ton), sd(T2on), sd(Uon)
            for L in lengths:
                nl = int(round(L/CELL)); ys = lambda A: boxsum(A, nl, 0)
                a_on, a2_on, e_on, e2_on, u_on = ys(Won), ys(W2on), ys(Ton), ys(T2on), ys(Uon)
                a_sd, a2_sd, e_sd, e2_sd, u_sd = ys(Wsd), ys(W2sd), ys(Tsd), ys(T2sd), ys(Usd)
                expect_on = nw*nl*CELL**2/hp.nside2pixarea(NSIDE, degrees=True)
                ok = (u_on >= 0.7*expect_on) & (u_sd >= 0.6*2*expect_on) & (e_sd > 0) & (e_on > 0)
                with np.errstate(all="ignore"):
                    r_ = a_sd/e_sd; mu = r_*e_on
                    var = a2_on + (e_on/e_sd)**2*a2_sd + r_**2*e2_on + (r_*e_on/e_sd)**2*e2_sd
                    Z = np.where(ok & (var > 0), (a_on - mu)/np.sqrt(var), -99.0)
                Z[:, :off] = -99; Z[:, -off:] = -99
                mx = ndimage.maximum_filter(Z, size=(max(3, nl//2), max(3, 2*nw)))
                jv, iu_ = np.nonzero((Z >= zmin) & (Z == mx))
                if len(jv):
                    nq = max(1, nl//4); qa, qa2, qe, qe2 = boxsum(Won, nq, 0), boxsum(W2on, nq, 0), boxsum(Ton, nq, 0), boxsum(T2on, nq, 0)
                    offs = [-(3*nl)//8, -nl//8, nl//8, (3*nl)//8]
                for j, i in zip(jv, iu_):
                    exc = []; zq = []
                    for o in offs:
                        jj = min(max(j + o, 0), nb - 1)
                        ex = qa[jj, i] - r_[j, i]*qe[jj, i]
                        exc.append(ex); zq.append(ex/np.sqrt(max(qa2[jj, i] + r_[j, i]**2*qe2[jj, i], 1e-12)))
                    tot = a_on[j, i] - mu[j, i]
                    out.append((th, -h + (i+0.5)*CELL, -h + (j+0.5)*CELL, w, L, Z[j, i], a_on[j, i], mu[j, i],
                                int(np.sum(np.array(zq) >= 1.0)), float(max(exc)/tot) if tot > 0 else 9.0, float(min(zq))))
    return np.array(out, dtype=[("theta", "f4"), ("u", "f4"), ("v", "f4"), ("w", "f4"), ("L", "f4"),
                                ("Z", "f4"), ("n_on", "f4"), ("mu", "f4"), ("nq_pos", "i2"), ("fmax_q", "f4"), ("zq_min", "f4")])
