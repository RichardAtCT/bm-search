"""Novelty check of the strong candidate companions: MOCAdb (coord search, 10") and VizieR (CfA mirror)
for 178 ultracool / wide-binary catalogues (keyword-selected, plus El-Badry+2021, WDS, Rothermich+2024).
Positions are moved to J2000 with the CatWISE/Gaia motion. Raw answers cached in data/raw/companions/novelty/."""
import json, re, time, os, urllib.parse, urllib.request, warnings
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from comp_common import REPO, move_deg, GAIA_DR4_JYEAR
warnings.filterwarnings("ignore")
ND = REPO / "data/raw/companions/novelty"


def moca(ra, dec, r=10):
    data = urllib.parse.urlencode({"search-type": "star", "search-query": f"coord({ra},{dec},{r})"}).encode()
    for k in range(4):
        try:
            d = json.loads(urllib.request.urlopen(urllib.request.Request("https://mocadb.ca/api/search", data=data), timeout=120).read())
            txt = " | ".join(re.sub("<[^>]+>", "", f"{x.get('label','')} {x.get('value','')}").strip() for s in d for x in s.get("data", []))
            return "" if "No object was found" in txt else txt[:3000]
        except Exception as e:
            err = str(e); time.sleep(5 * (k + 1))
    return "ERROR " + err


def main():
    from astroquery.vizier import Vizier
    c = pd.read_csv(REPO / "data/derived/companions/candidates_vetted.csv", dtype={"cc_flags": str})
    s = c[c.strong].copy().reset_index(drop=True)
    ra, dec = move_deg(s.ra2017, s.dec2017, s.pmra_mas_yr, s.pmdec_mas_yr, GAIA_DR4_JYEAR, 2000.0)
    s["ra2000"], s["dec2000"] = np.asarray(ra), np.asarray(dec)
    mc_path = ND / "moca.json"
    mc = json.load(open(mc_path)) if mc_path.exists() else {}
    todo = [i for i in range(len(s)) if str(i) not in mc]
    with ThreadPoolExecutor(4) as ex:
        for i, res in zip(todo, ex.map(lambda i: moca(s.ra2000[i], s.dec2000[i]), todo)):
            mc[str(i)] = res
    json.dump(mc, open(mc_path, "w"))
    s["mocadb"] = [mc[str(i)] for i in range(len(s))]
    cats = json.load(open(ND / "vz_rel.json"))
    coords = SkyCoord(s.ra2000.values * u.deg, s.dec2000.values * u.deg)
    v = Vizier(columns=["_RAJ2000", "_DEJ2000"], row_limit=-1); v.VIZIER_SERVER = "vizier.cfa.harvard.edu"; v.TIMEOUT = 180
    log = ND / "vz_log.tsv"
    done = set(l.split("\t")[0] for l in open(log)) if log.exists() else set()
    with open(log, "a") as f:
        for cat in cats:
            if cat in done:
                continue
            res = None
            for k in range(3):
                try:
                    res = v.query_region(coords, radius=10 * u.arcsec, catalog=[cat]); break
                except Exception:
                    time.sleep(10)
            if res is None:
                f.write(f"{cat}\tERROR\t\n"); f.flush(); continue
            pairs = []  # _q from multi-position queries is unreliable: re-match the returned rows by position
            for name in res.keys():
                t = res[name]
                rc = SkyCoord(np.asarray(t["_RAJ2000"], float) * u.deg, np.asarray(t["_DEJ2000"], float) * u.deg)
                i, d2, _ = rc.match_to_catalog_sky(coords)
                pairs += [f"{int(q)+1}:{name}:{r:.2f}" for q, r in zip(i, d2.arcsec) if r <= 10]
            f.write(f"{cat}\tOK\t{';'.join(pairs)}\n"); f.flush()
    hits = {i: [] for i in range(len(s))}
    errors = 0
    for line in open(log):
        cat, st, p = (line.rstrip("\n").split("\t") + [""])[:3]
        errors += st == "ERROR"
        for x in filter(None, p.split(";")):
            q, name, r = x.split(":", 2)[0], x.split(":")[1], x.split(":")[-1]
            if float(r) <= 5:
                hits[int(q) - 1].append(f"{name} ({float(r):.1f}\")")
    s["vizier"] = [";".join(sorted(set(hits[i]))) for i in range(len(s))]
    s["vizier_errors"] = errors
    def moca_listed(t):
        # a MOCAdb object within 3" that carries a spectral type or a non-Gaia designation counts as listed
        if not t:
            return ""
        objs = re.findall(r"(\d+) (.+?) \(([\d.]+) arcsec\)(, SPT = ([^|]+))?", t)
        if objs:
            near = [o for o in objs if float(o[2]) <= 3]
            good = [o for o in near if o[4] or not o[1].startswith("Gaia")]
            return "; ".join(f"{o[1]} ({o[2]}\"){' SpT ' + o[4].strip() if o[4] else ''}" for o in good)
        name = re.search(r"Designation:\s+(.+?) \|", t); spt = re.search(r"Spectral Type:?\s+([^|]+)", t)
        nm = name.group(1) if name else "?"
        return "" if (nm.startswith("Gaia") and not spt) else f"{nm}{' SpT ' + spt.group(1).strip() if spt else ''}"
    s["mocadb_listed"] = s.mocadb.map(moca_listed)
    s["novel"] = (s.mocadb_listed == "") & (s.vizier == "") & (s.novelty == "not in SIMBAD as UCD")
    s.to_csv(REPO / "data/derived/companions/candidates_novelty.csv", index=False)
    print("strong", len(s), "MOCAdb listed", (s.mocadb_listed != "").sum(), "VizieR hits", (s.vizier != "").sum(),
          "catalogue errors", errors, "unlisted everywhere", int(s.novel.sum()))


if __name__ == "__main__":
    main()
