"""Can we trust the spectra of companions close to bright hosts?

For each companion, plant a fake dwarf on the far side of its host at the same separation (template spectrum of a
known type, with the companion's expected flux), then extract and type it exactly like the real one.
A second extraction at that mirror position with no fake shows what the host's glare alone looks like.
Output: out/spherex/companion_fakes.csv
"""
from types import SimpleNamespace

from photometry import NB, extract, neighbour_list
from type_targets import M_W2, OUT
from typing_fit import *

s = pd.read_csv(DER / "sample_astrom.csv")
short = pd.read_csv("/mnt/project-files/bm-search/wide-companions/shortlist.csv").set_index("name")
Z = dict(np.load(DER / "templates.npz"))
rows = []
for r in s[s.role.str.startswith("comp")].itertuples():
    nb = NB[NB.key == r.key]
    nbs = neighbour_list(r, nb, keep_close=True)
    sep = short.sep_arcsec[r.name]
    d = np.array([np.hypot(o[0], o[1]) for o in nbs])
    cand = [i for i in range(len(nbs)) if abs(d[i] - sep) < 1.5]
    if not cand:
        print(r.name, "host not in neighbour list", sep, d.round(1))
        continue
    h = nbs[min(cand, key=lambda i: nbs[i][5])]
    shift = (2 * h[0], 2 * h[1])
    dist = short.dist_pc[r.name]
    for typ in (8, 11, 14):
        w2 = M_W2[typ] + 5 * np.log10(dist / 10)
        flux = 171.787e6 * 10 ** (-0.4 * w2)
        tm = Z["T"][np.argmin(abs(Z["grid"] - typ))]
        tm = tm / tm[(BINS > 4.2) & (BINS < 4.96)].mean() * flux
        t, _ = extract(r, nb, inject=lambda w: np.interp(w, BINS, tm), shift=shift)
        f, e, sc, n = bin_spectrum(t)
        q = fit_own(f, e, Z)
        rows.append(dict(name=r.name, sep_arcsec=sep, host_g=h[5], fake_type=typ, fake_w2=w2, got_type=q["mean"], snr=q["snr"],
                         red_chi2=q["red_chi2"], flux_ratio=np.nanmedian((f / tm)[(BINS > 1) & (BINS < 4.2)])))
    t, _ = extract(r, nb, inject=lambda w: 0 * w, shift=shift)
    f, e, *_ = bin_spectrum(t)
    rows.append(dict(name=r.name, sep_arcsec=sep, host_g=h[5], fake_type=np.nan, fake_w2=np.nan, snr=np.nanmedian(f / e),
                     flux_ratio=np.nanmedian((f / tm)[(BINS > 1) & (BINS < 4.2)])))
o = pd.DataFrame(rows).round(2)
o.to_csv(OUT / "companion_fakes.csv", index=False)
print(o.to_string())
