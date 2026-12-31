"""Build M6-L7 comparison spectra from bright known dwarfs, all extracted with photometry.py.

In each SPHEREx channel, ln(flux) is a local-linear function of literature type (Gaussian kernel, 1 subtype).
The scatter of individual dwarfs about it, per channel, is kept: it is the real spread within a type and is used
as the model error in the fit. Output: data/derived/spherex/templates.npz
"""
from typing_fit import *

GRID = np.arange(6, 17.01, 0.25)


def build(keys, types, width=1.0, exclude=None):
    F, E = [], []
    for k in keys:
        f, e, *_ = bin_spectrum(pd.read_csv(DER / f"spectra/{k}.csv"))
        F.append(f), E.append(e)
    F, E, x = np.array(F), np.array(E), np.asarray(types, float)
    ref = (BINS > 1.2) & (BINS < 4.2)
    F, E = (v / np.nanmedian(np.where(ref, F, np.nan), axis=1)[:, None] for v in (F, E))
    use = np.ones(len(x), bool)
    for it in range(8):
        T = kernel(x[use], F[use], E[use], GRID, width)
        P = np.array([np.exp([np.interp(q, GRID, np.log(T[:, j])) for j in range(len(BINS))]) for q in x])
        r = F / P
        s = np.nanmedian(r[:, ref], axis=1)
        F, E = F / s[:, None], E / s[:, None]
        dev = np.nanmedian(np.abs(r[:, ref] / s[:, None] - 1), axis=1)
        use = dev < max(3 * np.median(dev), 0.12)  # blended or mistyped dwarfs out
    r = np.log(np.clip(F[use] / P[use], 0.05, None))
    w = 1.4826 * np.nanmedian(np.abs(r - np.nanmedian(r, axis=0)), axis=0)
    meas = np.nanmedian(E[use] / F[use], axis=0)
    spread = np.sqrt(np.clip(w ** 2 - meas ** 2, 0.03 ** 2, 0.4 ** 2))
    return T, spread, use


def kernel(x, F, E, grid, width):
    out = np.full((len(grid), F.shape[1]), np.nan)
    for j in range(F.shape[1]):
        ok = np.isfinite(F[:, j]) & (F[:, j] > 0.02)
        y, xx = np.log(F[ok, j]), x[ok]
        wm = 1 / ((E[ok, j] / F[ok, j]) ** 2 + 0.08 ** 2)
        for i, g in enumerate(grid):
            w = np.sqrt(wm * np.exp(-0.5 * ((xx - g) / width) ** 2))
            A = np.array([np.ones(len(xx)), xx - g]).T
            for _ in range(3):  # robust reweighting
                p = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)[0]
                w = np.sqrt(wm * np.exp(-0.5 * ((xx - g) / width) ** 2) / (1 + ((y - A @ p) / 0.2) ** 2))
            out[i, j] = np.exp(p[0])
    return out


if __name__ == "__main__":
    s = pd.read_csv(DER / "sample_astrom.csv")
    s = s[(s.role == "template") & np.array([(DER / f"spectra/{k}.csv").exists() for k in s.key])]
    T, spread, use = build(s.key.tolist(), s.spt_num.values)
    np.savez(DER / "templates.npz", grid=GRID, T=T, spread=spread, bins=BINS)
    print(f"{use.sum()} of {len(s)} template dwarfs kept; dropped:", s[~use][["key", "name", "spt_lit"]].values.tolist())
    print("spread within a type, median over channels:", np.median(spread[USE]).round(3))
