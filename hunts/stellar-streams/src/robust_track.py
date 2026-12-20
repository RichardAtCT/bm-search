"""Robustness checks for a targeted track test (not preregistered; reported as such):
fit ranges |phi2| <= 8, 5, 3 deg; background polynomial orders 2-4; and the on/control ratio profile."""
import sys, json, numpy as np
from scipy.optimize import minimize
name, sig = sys.argv[1], float(sys.argv[2])
p = json.load(open(f"/tmp/streams/runs/targets/{name}_profile.json")); x = np.array(p["x"]); e = np.array(p["expo"])
def fit(n, ex, xx, order, ctrl=None):
    g = np.exp(-0.5*(xx/sig)**2)/np.sqrt(2*np.pi)/sig
    base = (ctrl/ex) if ctrl is not None else 1.0   # template shape from controls (per area)
    def nll(q, A):
        poly = np.polyval(q[::-1], xx)
        mu = ex*(poly*base + A*g)
        return 1e12 if np.any(mu <= 0) else np.sum(mu - n*np.log(mu))
    q0 = np.zeros(order + 1); q0[0] = n.sum()/(ex*base).sum() if ctrl is not None else n.sum()/ex.sum()
    r0 = minimize(lambda q: nll(q, 0.0), q0, method="Nelder-Mead", options=dict(maxiter=40000, maxfev=40000, xatol=1e-8, fatol=1e-6))
    r1 = minimize(lambda qa: nll(qa[:-1], qa[-1]), np.r_[r0.x, 0.0], method="Nelder-Mead", options=dict(maxiter=40000, maxfev=40000, xatol=1e-8, fatol=1e-6))
    A = r1.x[-1]; return A, np.sign(A)*np.sqrt(max(2*(r0.fun - r1.fun), 0))
good = e > 0.3*np.median(e)
ctl = np.array(p["red1"]) + np.array(p["red2"])
for k in ["on", "red1", "red2"]:
    n = np.array(p[k], float)
    row = []
    for R in (8, 5, 3):
        m = good & (np.abs(x) <= R)
        for order in (2, 3, 4):
            A, Z = fit(n[m], e[m], x[m], order); row.append(f"R{R}/o{order}: A={A:6.1f} Z={Z:5.1f}")
    print(k, " | ".join(row))
n = np.array(p["on"], float)
for R in (8, 5, 3):
    m = good & (np.abs(x) <= R) & (ctl > 0)
    for order in (0, 1, 2):
        A, Z = fit(n[m], e[m], x[m], order, ctrl=ctl[m].astype(float)); print(f"on with control-shape background R{R}/o{order}: A={A:6.1f} Z={Z:5.1f}")
