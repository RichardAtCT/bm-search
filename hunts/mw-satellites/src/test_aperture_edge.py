"""Null check of the comparison-aperture p-values (review 2026-12-20).

A field with no satellite: stars uniform on the sky inside a 0.8 deg Gaia cone, PMs from a broad
field distribution. Under the null, p-values should be uniform: P(p <= 0.05) = 0.05 and mean p = 0.5. Run the test with the
original comparison annulus (apertures reaching past the cone edge) and with the fix
(data_radius_deg=0.8). usage: python src/test_aperture_edge.py [n_trials]"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import gaiapm
from mfilter import untangent

gaiapm.reflex_pm = lambda ra, dec, d: (0.0, 0.0)   # no astropy frame transform needed for a synthetic field


def field(rng, n_per_deg2, R=0.8):
    n = rng.poisson(n_per_deg2 * np.pi * R ** 2)
    r = R * np.sqrt(rng.uniform(size=n)); th = rng.uniform(0, 2 * np.pi, n)
    ra, dec = untangent(r * np.cos(th), r * np.sin(th), 150.0, -30.0)
    return pd.DataFrame(dict(ra=ra, dec=dec, pmra=rng.normal(0, 3, n), pmdec=rng.normal(0, 3, n),
                             pmra_error=np.full(n, 0.5), pmdec_error=np.full(n, 0.5),
                             parallax=np.zeros(n), parallax_error=np.full(n, 0.3), ruwe=np.ones(n)))


def main(n_trials=200):
    rng = np.random.default_rng(1)
    for r_ap_arcmin in (3, 6, 12):
        out = {}
        for label, dr in (("original", None), ("fixed", 0.8)):
            ps, pg = [], []
            for k in range(n_trials):
                s = field(np.random.default_rng(k), 400)
                r = gaiapm.aperture_test(s, 150.0, -30.0, 18.0, r_ap_arcmin / 60, n_rand=300, seed=k, data_radius_deg=dr)
                ps.append(r["p_sel"]); pg.append(r["p_grp"])
            ps, pg = np.array(ps), np.array(pg)
            out[label] = (np.mean(ps <= 0.05), np.mean(pg <= 0.05), np.mean(ps), np.mean(pg))
        o, f = out["original"], out["fixed"]
        print(f"r_ap {r_ap_arcmin:2d}': P(p_sel<=0.05) {o[0]:.3f} -> {f[0]:.3f}; P(p_grp<=0.05) {o[1]:.3f} -> {f[1]:.3f}; "
              f"mean p_sel {o[2]:.3f} -> {f[2]:.3f}; mean p_grp {o[3]:.3f} -> {f[3]:.3f} (null: 0.05 and 0.50)")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 200)
