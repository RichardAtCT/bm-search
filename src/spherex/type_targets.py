"""Type every extracted object with the method fixed in prereg/spherex_typing.md.

Output: out/spherex/types.csv (one row per object) and out/spherex/spectra/<name>.csv (binned spectra of our targets)
"""
import sys

from photometry import NB, extract, neighbour_list
from types import SimpleNamespace
from typing_fit import *

OUT = REPO / "out/spherex"
W2BAND = (BINS > 4.2) & (BINS < 4.96)
M_W2 = {8: 9.8, 9: 10.1, 10: 10.4, 11: 10.6, 12: 10.8, 13: 11.0, 14: 11.2, 15: 11.4, 16: 11.6, 17: 11.8}  # approximate


def spec_w2(q, Z):
    i = np.argmin(abs(Z["grid"] - q["mean"]))
    fnu = q["scale"] * Z["T"][i][W2BAND].mean()
    return -2.5 * np.log10(fnu / 171.787e6)


def main():
    s = pd.read_csv(DER / "sample_astrom.csv")
    s = s[np.array([(DER / f"spectra/{k}.csv").exists() for k in s.key])]
    Z = dict(np.load(DER / "templates.npz"))
    Gf = grid(load_templates())
    pec = {k: v for k, v in load_templates("other").items()}
    (OUT / "spectra").mkdir(parents=True, exist_ok=True)
    rows = []
    for r in s.itertuples():
        t = pd.read_csv(DER / f"spectra/{r.key}.csv")
        f, e, sc, n = bin_spectrum(t)
        q = fit_own(f, e, Z)
        g = fit(f, e, Gf)
        cf = min((chi2(f, e, tm)[0], k) for k, tm in Gf.items())
        cp = min((chi2(f, e, tm)[0] + (26.2 if ("δ" in k or "esd" in k) else 12.4), k) for k, tm in pec.items())
        nbs = neighbour_list(r, NB[NB.key == r.key], keep_close=r.role.startswith("comp"))
        d = min((np.hypot(o[0], o[1]) for o in nbs), default=np.nan)
        w2 = spec_w2(q, Z)
        why = []
        if q["snr"] < 5: why.append(f"S/N {q['snr']:.1f} per channel")
        if q["red_chi2"] > 2: why.append(f"poor fit (chi2 {q['red_chi2']:.1f})")
        if np.isfinite(r.w2_mag) and abs(w2 - r.w2_mag) > 0.285: why.append(f"flux differs from W2 by {w2 - r.w2_mag:+.2f} mag")
        rows.append(dict(key=r.key, role=r.role, name=r.name, w2_mag=r.w2_mag, w2_spherex=w2, n_images=n, snr_channel=q["snr"],
                         type_num=q["mean"], type=type_name(q["mean"]), fit_sd=q["sd"], red_chi2=q["red_chi2"],
                         published_grid_type=type_name(g["best"]), published_grid_chi2=g["red_chi2"],
                         peculiar_best=cp[1], peculiar_gain=cf[0] - cp[0], nearest_neighbour_arcsec=d,
                         blended=bool(d < 6.2), usable=not why, reason="; ".join(why), spt_lit=r.spt_lit, spt_lit_num=r.spt_num))
        if not r.role.startswith(("temp", "vali")):
            pd.DataFrame(dict(wave_um=BINS, flux_ujy=f, err_ujy=e)).to_csv(OUT / f"spectra/{r.name.replace(' ', '_')}.csv", index=False, float_format="%.5g")
    o = pd.DataFrame(rows)
    o.round(3).to_csv(OUT / "types.csv", index=False)
    return o


if __name__ == "__main__":
    o = main()
    v = o[o.role == "validation"]
    d = v.type_num - v.spt_lit_num
    print("validation: usable", v.usable.sum(), "of", len(v), "| all med %.2f p68 %.2f p90 %.2f" % (d.median(), d.abs().quantile(.68), d.abs().quantile(.9)))
    print("W2 check on controls: median %.3f sd %.3f" % ((v.w2_spherex - v.w2_mag).median(), 1.48 * (v.w2_spherex - v.w2_mag).abs().median()))
    print("peculiar flags among normal controls:", (v.peculiar_gain > 0).sum(), v[v.peculiar_gain > 0].peculiar_best.tolist())
    pd.set_option("display.width", 250)
    print(o[~o.role.isin(["validation", "template"])][["key", "name", "w2_mag", "w2_spherex", "snr_channel", "type", "type_num", "red_chi2", "published_grid_type",
          "peculiar_best", "peculiar_gain", "nearest_neighbour_arcsec", "usable", "reason"]].round(2).to_string())
