"""Predicted DR11 matched-filter excess along a claimed stream from its published Gaia giant excess.
SSP: MIST [Fe/H]=-2, 12.6 Gyr, Kroupa IMF. Gaia G of giants approximated as G = r_DECam (for g-r ~ 0.5-0.8 the
Riello et al. 2021 SDSS relation gives |G - r| < 0.05; BHB stars G ~ r + 0.1). A 'giant' is an SSP star past the
main-sequence turnoff phase (MIST phase >= 2: RGB, HB, AGB) with G0 + DM in the paper's magnitude window.
Our selection: 17 < g0 < 23.2, on the isochrone filter at the stream DM, with photometric errors for a
typical depth (5-sigma g = 24.6, r = 24.1). Output: stars selected per giant, and the prediction."""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from popsynth import SSP
from build_maps import SEL, G_BRIGHT, G_FAINT
rng = np.random.default_rng(7)
S = SSP()
def ratio(dm, gwin, depth_g=24.6, depth_r=24.1, n=3_000_000):
    m = None
    from popsynth import kroupa_sample
    mm = kroupa_sample(n, S.mmin, S.mmax, rng)
    G = np.interp(mm, S.m, S.G); R = np.interp(mm, S.m, S.R)
    ph = np.interp(mm, S.m, S.d.phase.values)
    giant = (ph >= 1.5) & (R + dm >= gwin[0]) & (R + dm <= gwin[1])
    g0, r0 = G + dm, R + dm
    sng = 5*10**(-0.4*(g0 - depth_g)); snr = 5*10**(-0.4*(r0 - depth_r))
    ge, re = 1.0857/sng, 1.0857/snr
    g = g0 + rng.normal(0, 1, n)*ge; r = r0 + rng.normal(0, 1, n)*re
    ok = (sng > 3) & (snr > 3) & (g > G_BRIGHT) & (g < G_FAINT)
    sel = ok & SEL["on"].select(g, g - r, np.hypot(ge, re), dm)
    return sel.sum() / max(giant.sum(), 1), giant.sum(), sel.sum()
if __name__ == "__main__":
    for name, dm, win, exc, err in [("Serpens-24", 16.95, (15.45, 19.13), 26.0, np.sqrt(30 + 4)),
                                    ("CorBor-Serpens", 16.52, (15.0, 19.0), 5.0, np.sqrt(6 + 1))]:
        q, ng, ns = ratio(dm, win)
        print(f"{name}: DM {dm}, selected stars per giant = {q:.1f} (SSP giants {ng}, selected {ns}); "
              f"giant excess {exc:.0f} +- {err:.1f} -> predicted selected excess >= {q*exc:.0f} +- {q*err:.0f}")
