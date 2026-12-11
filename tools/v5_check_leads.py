"""Second, independent motion check on v4 leads with shift-and-stack (src/shift_stack.py).

Only leads moving >= 0.3"/yr per CatWISE are testable (slower movers are absorbed by the
static template). Resumable: appends one row per lead to out/v5_trial/lead_motion_check.csv.
Usage: python tools/v5_check_leads.py [max_seconds]
"""
import os, sys, time, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "src")
import numpy as np, pandas as pd
import common as C, shift_stack as S

OUT = "out/v5_trial/lead_motion_check.csv"
budget = float(sys.argv[1]) if len(sys.argv) > 1 else 1e9
t_start = time.time()
leads = []
for f in ["test7", "test8", "test9"]:
    v = pd.read_csv(f"out/{f}/vet_notes.csv")
    l = v[(v.auto_label == "lead") & (v.pm_arcsec_yr >= 0.3)].assign(field=f)
    cw = pd.read_parquet(C.derived_dir(f) / "catwise.parquet")[["source_id", "pmra_arcsec_yr", "pmdec_arcsec_yr"]]
    leads.append(l.merge(cw, on="source_id", how="left"))
leads = pd.concat(leads, ignore_index=True)
done = set(pd.read_csv(OUT).source_id) if os.path.exists(OUT) else set()
grid = np.round(np.arange(-2.0, 2.0001, 0.1), 1)
for _, r in leads.iterrows():
    if r.source_id in done:
        continue
    if time.time() - t_start > budget:
        break
    ep = S.build_epochs(r.ra_deg, r.dec_deg)
    n = ep.img.shape[1]; c = (n - 1) // 2
    centre = lambda m: float(m[c - 2:c + 3, c - 2:c + 3].max())
    snr_cw = centre(S.stack_snr(ep, r.pmra_arcsec_yr, r.pmdec_arcsec_yr))
    snr_static = centre(S.stack_snr(ep, 0.0, 0.0))
    best = (-np.inf, 0, 0)
    for mx in grid:
        for my in grid:
            if np.hypot(mx, my) < 0.2:
                continue
            v = centre(S.stack_snr(ep, mx, my))
            if v > best[0]:
                best = (v, mx, my)
    dpm = float(np.hypot(best[1] - r.pmra_arcsec_yr, best[2] - r.pmdec_arcsec_yr))
    if best[0] >= 5 and dpm < 0.3 and best[0] - snr_static >= 2:
        verdict = "motion confirmed"
    elif snr_cw < 3 and best[0] < 4:
        verdict = "no motion signal"
    else:
        verdict = "unclear"
    row = dict(field=r.field, source_id=r.source_id, source_name=r.source_name, ra_deg=r.ra_deg, dec_deg=r.dec_deg,
               w2mpro=r.w2mpro, w1w2=r.w1w2, pm_arcsec_yr=r.pm_arcsec_yr,
               cw_pmra_arcsec_yr=r.pmra_arcsec_yr, cw_pmdec_arcsec_yr=r.pmdec_arcsec_yr,
               n_visits=len(ep.mjd), n_frames=int(ep.nframes.sum()), snr_at_catwise_motion=round(snr_cw, 2),
               snr_static=round(snr_static, 2), best_snr=round(best[0], 2), best_pmra=best[1], best_pmdec=best[2],
               best_minus_catwise_pm=round(dpm, 3), verdict=verdict)
    pd.DataFrame([row]).to_csv(OUT, mode="a", header=not os.path.exists(OUT), index=False)
    print(row["field"], row["source_name"], row["verdict"], row["best_snr"], flush=True)
print("remaining", len(leads) - len(set(pd.read_csv(OUT).source_id)) if os.path.exists(OUT) else len(leads))
