"""TOI-1260: is the HARPS-N RV trend significant once stellar activity is modelled as correlated noise?

The census entry fitted a line plus sinusoids for planets b, c, d to the 33 HARPS-N RVs of
Georgieva et al. 2021 (arXiv:2104.05653) with white noise + jitter and found +26.4 +- 4.4 m/s/yr.
TOI-1260 is moderately active (rotation ~30-34 d, Georgieva+2021; both Georgieva+2021 and
Lam+2023, arXiv:2212.04307, model the RVs with a Gaussian process). Over a 152-day window,
rotation-modulated activity with a coherence time of a few rotations can mimic a slope, so a
white-noise error on the slope is too small.

This script refits the same mean model (offset, slope, three circular planets) with a
quasi-periodic GP (amplitude, coherence time, period 20-45 d, jitter), by maximum likelihood,
with the slope marginalised analytically (generalised least squares). It then repeats the fit
with the period fixed at 32 d and the coherence time fixed on a grid, to show how much the
answer depends on the noise model.

Input: the e-print source of arXiv:2104.05653 (table all_rv.tex), cached in lit/2104.05653/.
Output: out/toi1260_rv_gp.json.  Run from hunts/dr4-known-hosts/.
"""
import io, json, os, re, tarfile, urllib.request
import numpy as np
from scipy.optimize import minimize

SRC = "lit/2104.05653/all_rv.tex"
PLANET_P_D = (3.127, 7.493, 16.61)


def load_rvs():
    if not os.path.exists(SRC):
        os.makedirs(os.path.dirname(SRC), exist_ok=True)
        raw = urllib.request.urlopen("https://arxiv.org/e-print/2104.05653", timeout=120).read()
        with tarfile.open(fileobj=io.BytesIO(raw)) as tf:
            open(SRC, "wb").write(tf.extractfile("all_rv.tex").read())
    rows = [l for l in open(SRC) if re.match(r"^\s*\d{4}\.\d+", l)]
    d = np.array([[float(x) for x in r.replace("\\\\", "").split("&")[:3]] for r in rows])
    return d[:, 0], d[:, 1], d[:, 2]  # BJD-2457000, RV (m/s), error (m/s)


def design(t, slope=True):
    tt_yr = (t - t.mean()) / 365.25
    cols = [np.ones_like(t)] + ([tt_yr] if slope else [])
    for p in PLANET_P_D:
        cols += [np.sin(2 * np.pi * t / p), np.cos(2 * np.pi * t / p)]
    return np.column_stack(cols)


def gls(t, rv, e, M, amp, lam_d, gamma, prot_d, jit):
    """Negative log-likelihood (ML, mean parameters profiled) and the linear solution."""
    dt = t[:, None] - t[None, :]
    C = amp ** 2 * np.exp(-dt ** 2 / (2 * lam_d ** 2) - gamma * np.sin(np.pi * dt / prot_d) ** 2) \
        + np.diag(e ** 2 + jit ** 2)
    L = np.linalg.cholesky(C)
    Ci = np.linalg.inv(C)
    F = M.T @ Ci @ M
    x = np.linalg.solve(F, M.T @ Ci @ rv)
    r = rv - M @ x
    nll = 0.5 * r @ Ci @ r + np.log(np.diag(L)).sum() + 0.5 * len(t) * np.log(2 * np.pi)
    return nll, x, np.linalg.inv(F)


def fit_free(t, rv, e, slope):
    M = design(t, slope)

    def f(p):
        amp, lam, gam, prot, jit = np.exp(p[0]), np.exp(p[1]), np.exp(p[2]), p[3], np.exp(p[4])
        if not (20 < prot < 45 and 10 < lam < 500 and 0.05 < gam < 20):
            return 1e9
        return gls(t, rv, e, M, amp, lam, gam, prot, jit)[0]
    best = None
    for a0 in (2, 5, 10):
        for l0 in (20, 50, 150):
            for p0 in (25, 32, 40):
                r = minimize(f, [np.log(a0), np.log(l0), 0.0, p0, 0.0], method="Nelder-Mead",
                             options=dict(maxiter=4000, xatol=1e-4, fatol=1e-4))
                if best is None or r.fun < best.fun:
                    best = r
    p = best.x
    hyp = dict(amp_m_s=float(np.exp(p[0])), lam_d=float(np.exp(p[1])), gamma=float(np.exp(p[2])),
               prot_d=float(p[3]), jit_m_s=float(np.exp(p[4])))
    nll, x, cov = gls(t, rv, e, M, *[hyp[k] for k in ("amp_m_s", "lam_d", "gamma", "prot_d", "jit_m_s")])
    out = dict(nll=float(nll), **hyp)
    if slope:
        out.update(slope_m_s_yr=float(x[1]), slope_err_m_s_yr=float(np.sqrt(cov[1, 1])))
    return out


def white(t, rv, e):
    """White noise + ML jitter: the model the entry used."""
    M = design(t, True)

    def f(lj):
        v = e ** 2 + np.exp(lj) ** 2
        W = 1 / v
        x = np.linalg.solve(M.T @ (M * W[:, None]), M.T @ (rv * W))
        r = rv - M @ x
        return 0.5 * np.sum(r ** 2 / v + np.log(v))
    jit = float(np.exp(minimize(lambda p: f(p[0]), [0.0], method="Nelder-Mead").x[0]))
    W = 1 / (e ** 2 + jit ** 2)
    F = M.T @ (M * W[:, None])
    x = np.linalg.solve(F, M.T @ (rv * W))
    return dict(jit_m_s=jit, slope_m_s_yr=float(x[1]), slope_err_m_s_yr=float(np.sqrt(np.linalg.inv(F)[1, 1])))


def main():
    t, rv, e = load_rvs()
    res = dict(n_rv=int(len(t)), span_d=float(t.max() - t.min()), white_noise=white(t, rv, e))
    g1, g0 = fit_free(t, rv, e, True), fit_free(t, rv, e, False)
    res["gp_free"] = g1
    res["gp_free_no_slope_nll"] = g0["nll"]
    res["gp_delta_lnL_slope"] = g0["nll"] - g1["nll"]
    grid = []
    M = design(t, True)
    for lam in (20, 40, 64, 100, 200):
        f = lambda p: gls(t, rv, e, M, np.exp(p[0]), lam, 1.0, 32.0, np.exp(p[1]))[0]
        r = minimize(f, [np.log(6), 0.0], method="Nelder-Mead")
        nll, x, cov = gls(t, rv, e, M, np.exp(r.x[0]), lam, 1.0, 32.0, np.exp(r.x[1]))
        grid.append(dict(lam_d=lam, nll=float(nll), amp_m_s=float(np.exp(r.x[0])),
                         slope_m_s_yr=float(x[1]), slope_err_m_s_yr=float(np.sqrt(cov[1, 1]))))
    res["gp_fixed_prot32_grid"] = grid
    res["gaia_predicted_abs_slope_m_s_yr"] = dict(median=32, p5=5, p95=147, source="scripts/toi1260_rv.py")
    os.makedirs("out", exist_ok=True)
    json.dump(res, open("out/toi1260_rv_gp.json", "w"), indent=1)
    w = res["white_noise"]
    print(f"{res['n_rv']} RVs over {res['span_d']:.0f} d")
    print(f"white noise + jitter ({w['jit_m_s']:.1f} m/s): slope {w['slope_m_s_yr']:+.1f} +- {w['slope_err_m_s_yr']:.1f} m/s/yr")
    print(f"quasi-periodic GP (amp {g1['amp_m_s']:.1f} m/s, P {g1['prot_d']:.1f} d, lam {g1['lam_d']:.0f} d): "
          f"slope {g1['slope_m_s_yr']:+.1f} +- {g1['slope_err_m_s_yr']:.1f} m/s/yr; "
          f"delta lnL(slope) = {res['gp_delta_lnL_slope']:.2f}")
    for g in grid:
        print(f"  P=32 d fixed, lam {g['lam_d']:3d} d: slope {g['slope_m_s_yr']:+.1f} +- {g['slope_err_m_s_yr']:.1f}")


if __name__ == "__main__":
    main()
