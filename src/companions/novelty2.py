"""Novelty, second pass: re-query the VizieR catalogues that returned anything (from novelty.py's log) and
MOCAdb at 2", keeping row positions, and decide per row whether it is the candidate or its host:
a row is the candidate if it lies within 2" of the candidate (at J2000 or J2016) and closer to the
candidate than to the host. Writes candidates_novelty.csv columns vizier_cand, moca_cand, novel."""
import json, re, time, urllib.parse, urllib.request, warnings
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from comp_common import REPO, move_deg, GAIA_DR4_JYEAR, load_hosts
warnings.filterwarnings("ignore")
ND = REPO / "data/raw/companions/novelty"


def moca_rows(ra, dec, r=2):
    data = urllib.parse.urlencode({"search-type": "star", "search-query": f"coord({ra},{dec},{r})"}).encode()
    for k in range(4):
        try:
            d = json.loads(urllib.request.urlopen(urllib.request.Request("https://mocadb.ca/api/search", data=data), timeout=120).read())
            return " | ".join(re.sub("<[^>]+>", "", f"{x.get('label','')} {x.get('value','')}").strip() for s in d for x in s.get("data", []))[:3000]
        except Exception:
            time.sleep(5 * (k + 1))
    return "ERROR"


def main():
    from astroquery.vizier import Vizier
    p = REPO / "data/derived/companions/candidates_novelty.csv"
    s = pd.read_csv(p, dtype={"cc_flags": str})
    h = load_hosts().set_index("source_id").reindex(s.host_source_id.values)
    ep = {}
    for y in (2000.0, 2016.0):
        ep[("c", y)] = SkyCoord(*[np.asarray(x) for x in move_deg(s.ra2017, s.dec2017, s.pmra_mas_yr, s.pmdec_mas_yr, GAIA_DR4_JYEAR, y)], unit="deg")
        ep[("h", y)] = SkyCoord(*[np.asarray(x) for x in move_deg(h.ra.values, h.dec.values, h.pmra.values, h.pmdec.values, GAIA_DR4_JYEAR, y)], unit="deg")
    cats = [l.split("\t")[0] for l in open(ND / "vz_log.tsv") if l.rstrip("\n").split("\t")[2:] and l.rstrip("\n").split("\t")[2]]
    v = Vizier(columns=["_RAJ2000", "_DEJ2000", "**"], row_limit=-1); v.VIZIER_SERVER = "vizier.cfa.harvard.edu"; v.TIMEOUT = 300
    hits = {i: [] for i in range(len(s))}
    for cat in cats:
        res = None
        for k in range(3):
            try:
                res = v.query_region(ep[("c", 2000.0)], radius=12 * u.arcsec, catalog=[cat]); break
            except Exception:
                time.sleep(10)
        if res is None:
            print("ERROR", cat); continue
        for name in res.keys():
            t = res[name]
            rc = SkyCoord(np.asarray(t["_RAJ2000"], float) * u.deg, np.asarray(t["_DEJ2000"], float) * u.deg)
            for y in (2000.0, 2016.0):
                ic, dc, _ = rc.match_to_catalog_sky(ep[("c", y)])
                dh = rc.separation(ep[("h", y)][ic]).arcsec
                for j, (i, a, b) in enumerate(zip(ic, dc.arcsec, dh)):
                    if a < 2 and a < b:
                        hits[int(i)].append(name)
        print(cat, flush=True)
    s["vizier_cand"] = [";".join(sorted(set(hits[i]))) for i in range(len(s))]
    # MOCAdb at 2" around the candidate at J2016 (Gaia epoch) and J2000
    def one(i):
        out = []
        for y in (2016.0, 2000.0):
            c = ep[("c", y)][i]; t = moca_rows(c.ra.deg, c.dec.deg)
            if t and "No object was found" not in t and t != "ERROR":
                out.append(t)
        return " || ".join(out)
    cache = ND / "moca2.json"
    mc = json.load(open(cache)) if cache.exists() else {}
    todo = [i for i in range(len(s)) if str(i) not in mc]
    with ThreadPoolExecutor(4) as ex:
        for i, r in zip(todo, ex.map(one, todo)):
            mc[str(i)] = r
    json.dump(mc, open(cache, "w"))
    def listed(t):
        if not t:
            return ""
        names = re.findall(r"Designation:\s+(.+?) \|", t) + [m[1] for m in re.findall(r"(\d+) (.+?) \(([\d.]+) arcsec\)", t)]
        spts = re.findall(r"SPT = ([^|]+)|Spectral Type:?\s+([^|]+)", t)
        spts = [a or b for a, b in spts]
        good = [n for n in names if not n.startswith("Gaia")] + [f"SpT {x.strip()}" for x in spts]
        return "; ".join(sorted(set(good)))
    s["moca_cand"] = [listed(mc[str(i)]) for i in range(len(s))]
    s["novel"] = (s.vizier_cand == "") & (s.moca_cand == "") & (s.novelty == "not in SIMBAD as UCD")
    s.to_csv(p, index=False)
    cats_hit = s.vizier_cand.str.split(";").explode(); cats_hit = cats_hit[cats_hit != ""]
    print(cats_hit.str.rsplit("/", n=1).str[0].value_counts())
    print("VizieR (candidate itself)", (s.vizier_cand != "").sum(), "MOCAdb", (s.moca_cand != "").sum(), "novel", int(s.novel.sum()))


if __name__ == "__main__":
    main()
