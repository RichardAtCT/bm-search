"""Is each v4 lead really new? Cross-match against published brown dwarf lists.

SIMBAD was already checked in vet.py (a "lead" has no SIMBAD ultracool match). This adds
VizieR tables that SIMBAD may not fully ingest: confirmed brown dwarf compilations and
published candidate lists. Each table is downloaded whole once (VizieR CfA mirror; the
CDS server returned 404 on 2026-12-09) and cached in data/raw/vizier/ with the query and
a timestamp, then matched locally.

Positions: VizieR's computed _RAJ2000/_DEJ2000 (epoch varies by table, 2000-2020). The
match radius allows for that: 3" + lead motion (arcsec/yr) x 20 yr, capped at 30".

Labels per lead:
  known               in a confirmed brown dwarf compilation
  listed candidate    in a published candidate list (photometric, motion or companion)
  apparently new      in none of them (and not in SIMBAD, UltracoolSheet or Backyard Worlds)

Output: out/v4_heldout/lead_novelty.csv
"""
import sys
import warnings

warnings.filterwarnings("ignore")
sys.path.insert(0, "src")
import numpy as np
import pandas as pd

import common as C

# (catalogue, kind, short description)
CATALOGUES = [
    ("J/ApJS/253/7", "known", "Kirkpatrick+2021 20 pc L/T/Y census"),
    ("J/ApJS/240/19", "known", "Kirkpatrick+2019 T6+ within 20 pc, Spitzer parallaxes"),
    ("J/AJ/161/42", "known", "Best+2021 25 pc L0-T8 volume-limited sample"),
    ("J/ApJ/867/109", "known", "Kirkpatrick+2018 Y dwarf Spitzer astrometry"),
    ("J/AJ/159/257", "known", "Best+2020 UKIRT parallaxes of L/T dwarfs"),
    ("J/ApJ/889/74", "listed candidate", "Meisner+2020a CatWISE/Backyard Worlds cold dwarf candidates"),
    ("J/ApJ/899/123", "listed candidate", "Meisner+2020b Spitzer follow-up of CatWISE candidates"),
    ("J/ApJS/271/55", "listed candidate", "Kirkpatrick+2024 possible new 20 pc members"),
    ("J/AJ/167/253", "listed candidate", "Rothermich+2024 Backyard Worlds co-moving companions"),
    ("J/A+A/695/A195", "listed candidate", "Karpov+2025 unTimely high-motion candidates"),
    ("J/A+A/589/A49", "listed candidate", "Skrzypek+2016 photometric L/T candidates"),
    ("J/MNRAS/489/5301", "listed candidate", "Carnero Rosell+2019 DES photometric brown dwarfs"),
    ("J/A+A/619/L8", "listed candidate", "Reyle 2018 Gaia DR2 ultracool candidates"),
]
SERVER = "vizier.cfa.harvard.edu"


def load_catalogue(cat: str) -> pd.DataFrame:
    """All rows with positions from every table of one VizieR catalogue (cached)."""
    from astroquery.vizier import Vizier

    def run():
        v = Vizier(columns=["_RAJ2000", "_DEJ2000"], row_limit=-1)
        v.VIZIER_SERVER = SERVER
        v.TIMEOUT = 300
        parts = []
        tl = v.get_catalogs(cat)
        for k in tl.keys():
            t = tl[k]
            if "_RAJ2000" not in t.colnames:
                continue
            df = pd.DataFrame({"ra_deg": np.asarray(t["_RAJ2000"], float),
                               "dec_deg": np.asarray(t["_DEJ2000"], float)})
            parts.append(df.assign(table=k).dropna())
        return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=["ra_deg", "dec_deg", "table"])

    return C.cached_query("vizier", f"VizieR {SERVER} get_catalogs {cat} columns _RAJ2000,_DEJ2000",
                          run, name=cat.replace("/", "_").replace("+", "p"))


def main():
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    leads = []
    for f in ["test7", "test8", "test9"]:
        v = pd.read_csv(f"out/{f}/vet_notes.csv")
        leads.append(v[v.auto_label == "lead"].assign(field=f))
    leads = pd.concat(leads, ignore_index=True)
    cl = SkyCoord(leads.ra_deg.to_numpy() * u.deg, leads.dec_deg.to_numpy() * u.deg)
    radius = np.minimum(3.0 + leads.pm_arcsec_yr.to_numpy() * 20.0, 30.0)
    hits = [[] for _ in range(len(leads))]
    kinds = [set() for _ in range(len(leads))]
    loaded = []
    for cat, kind, desc in CATALOGUES:
        try:
            t = load_catalogue(cat)
        except Exception as e:
            print(f"{cat}: not loaded ({str(e)[:80]})")
            continue
        loaded.append((cat, len(t)))
        if not len(t):
            continue
        ct = SkyCoord(t.ra_deg.to_numpy() * u.deg, t.dec_deg.to_numpy() * u.deg)
        i_l, i_t, sep, _ = ct.search_around_sky(cl, 30 * u.arcsec)
        sep = sep.to(u.arcsec).value
        for a, s in zip(i_l, sep):
            if s <= radius[a]:
                hits[a].append(f"{cat} ({desc}) {s:.1f}\"")
                kinds[a].add(kind)
    leads["novelty"] = ["known" if "known" in k else "listed candidate" if k else "apparently new" for k in kinds]
    leads["novelty_matches"] = ["; ".join(sorted(set(h))) for h in hits]
    cols = ["field", "source_name", "source_id", "ra_deg", "dec_deg", "w2mpro", "w1w2", "pm_arcsec_yr", "novelty", "novelty_matches"]
    leads[cols].to_csv("out/v4_heldout/lead_novelty.csv", index=False)
    print("catalogues loaded:", loaded)
    print(leads.novelty.value_counts().to_string())


if __name__ == "__main__":
    main()
