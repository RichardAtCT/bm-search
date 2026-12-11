"""Optical check of novel candidates with Legacy Surveys DR10 Tractor (viewer cat.json, nearest source in a
+-2" box around the candidate moved to 2018.0; DR9 fallback). Gives g/r/i/z AB mags, morphology and a verdict:
  consistent  : point source, r - z >= 2.0 (or r undetected with z detected) -> colours allow M8 or later
  inconsistent: extended (galaxy) or r - z < 1.5 -> not an ultracool dwarf (or not the WISE source)
  unclear     : anything else; 'none' if no Tractor source within 2" (common for L/T, faint in z)
Cached: data/raw/companions/optical/<i>.html"""
import re, time, urllib.request, urllib.error
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
from comp_common import REPO, move_deg, GAIA_DR4_JYEAR
RAW = REPO / "data/raw/companions/optical"; RAW.mkdir(parents=True, exist_ok=True)


def fetch(i, ra, dec, layer):
    f = RAW / f"{i:03d}_{layer}.html"
    if not f.exists():
        d = 2 / 3600; dr = d / np.cos(np.radians(dec))
        u = f"https://www.legacysurvey.org/viewer/{layer}/cat.json?ralo={ra-dr:.6f}&rahi={ra+dr:.6f}&declo={dec-d:.6f}&dechi={dec+d:.6f}"
        for k in range(3):
            try:
                f.write_bytes(urllib.request.urlopen(u, timeout=30).read()); break
            except urllib.error.HTTPError as e:
                if e.code == 500:  # the viewer answers 500 when the box holds no source
                    f.write_text(""); break
                time.sleep(3)
            except Exception:
                time.sleep(3)
    if not f.exists():
        return None
    rows = dict((a, b.strip()) for a, b in re.findall(r"<th>(.*?)</th>\s*<td>(.*?)</td>", f.read_text(), re.S))
    return rows if "ra" in rows else {}


def mag(rows, b):
    try:
        fl, iv = float(rows.get(f"flux_{b}", "nan")), float(rows.get(f"flux_ivar_{b}", "0"))
    except ValueError:
        return np.nan
    return 22.5 - 2.5 * np.log10(fl) if iv > 0 and fl * np.sqrt(iv) > 3 else np.nan


def one(i, r):
    ra, dec = move_deg(r.ra2017, r.dec2017, r.pmra_mas_yr, r.pmdec_mas_yr, GAIA_DR4_JYEAR, 2018.0)
    ra, dec = float(ra), float(dec)
    for layer in ("ls-dr10", "ls-dr9"):
        rows = fetch(i, ra, dec, layer)
        if rows:
            out = {"ls_layer": layer, "ls_type": rows.get("type", "")}
            for b in "grizw1 w2".replace("w1 ", " w1 ").split():
                pass
            for b in ["g", "r", "i", "z", "w1", "w2"]:
                out[f"ls_{b}"] = mag(rows, b)
            return out
    return {"ls_layer": "", "ls_type": "none"}


def verdict(r):
    if r.ls_type in ("", "none"):
        return "none"
    if r.ls_type not in ("PSF",) and r.ls_type != "DUP":
        return "inconsistent"
    rz = r.ls_r - r.ls_z
    if (np.isfinite(rz) and rz >= 2.0) or (not np.isfinite(r.ls_r) and np.isfinite(r.ls_z)):
        return "consistent"
    if np.isfinite(rz) and rz < 1.5:
        return "inconsistent"
    return "unclear"


def main():
    p = REPO / "data/derived/companions/candidates_novelty.csv"
    s = pd.read_csv(p, dtype={"cc_flags": str})
    idx = s.index[s.novel]
    with ThreadPoolExecutor(4) as ex:
        res = list(ex.map(lambda i: one(i, s.loc[i]), idx))
    o = pd.DataFrame(res, index=idx)
    for c in o.columns:
        s.loc[idx, c] = o[c]
    s["optical"] = ""
    s.loc[idx, "optical"] = s.loc[idx].apply(verdict, axis=1)
    s.to_csv(p, index=False)
    print(s.loc[idx].groupby(["est_type", "optical"]).size())


if __name__ == "__main__":
    main()
