"""Vet Gaia passes: stream tracks, nearby large galaxies (HyperLEDA), galaxy clusters, SIMBAD, latitude."""
import sys, io, requests, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
from astropy.coordinates import SkyCoord; import astropy.units as u
from astroquery.vizier import Vizier
from astroquery.simbad import Simbad
Vizier.VIZIER_SERVER = "vizier.cfa.harvard.edu"
S = pd.read_parquet("/tmp/mws/streams_tracks.parquet"); Sc = SkyCoord(S.ra.values*u.deg, S.dec.values*u.deg)
CL = {"redmapper": "J/ApJS/224/1", "whl12": "J/ApJS/199/34", "zou21": "J/ApJS/253/56", "wen24": "J/ApJS/272/39", "abell": "VII/110A"}
def vet(ra, dec, dm, ap):
    c = SkyCoord(ra*u.deg, dec*u.deg); out = {}
    out["b"] = c.galactic.b.deg; out["l"] = c.galactic.l.deg
    sep = c.separation(Sc).deg; D = 10**((dm-10)/5)
    k = (sep < 1.0) & ((~np.isfinite(S.dist_kpc.values)) | (np.abs(5*np.log10(np.clip(S.dist_kpc.values, 1e-3, None)/D)) < 1.0))
    out["stream"] = ";".join(sorted(set(S.stream.values[k])))[:120]
    def viz(cat, rad_arcmin, cols):
        url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
        r = requests.get(url, params={"-source": cat, "-c": f"{ra} {dec}", "-c.rm": rad_arcmin, "-out": cols, "-out.max": 200}, timeout=120)
        lines = [l for l in r.text.splitlines() if l and not l.startswith("#")]
        if len(lines) < 3: return []
        return [l.split("\t") for l in lines[3:] if l.strip() and not l.startswith("-") and l.strip() not in ("_r","arcmin")]
    try:
        g = viz("VII/237/pgc", 20, "PGC,logD25")
        big = [x[0].strip() for x in g if len(x) > 1 and x[1].strip() and float(x[1]) > 1.0]
        out["big_gal"] = ";".join("PGC" + b for b in big[:5])
    except Exception as e: out["big_gal"] = "ERR"
    hits = []
    for n, cat in CL.items():
        try:
            x = viz(cat, 3, "_r")
            if x: hits.append(f"{n}:{len(x)}")
        except Exception: hits.append(f"{n}:ERR")
    out["gal_clusters"] = ";".join(hits)
    try:
        q = f"SELECT main_id, otype FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.1))=1"
        r = requests.post("https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", data=dict(QUERY=q, LANG="ADQL", REQUEST="doQuery", FORMAT="csv"), timeout=120)
        t = pd.read_csv(io.StringIO(r.text))
        keep = t[t.otype.astype(str).str.contains(r"Cl|GlC|Gl\?|OpC|As\*|^G|GrG|ClG|St\*|MGr|DwG|SCG|PaG|IG|LSB", regex=True)]
        out["simbad"] = ";".join((keep.main_id.astype(str) + "[" + keep.otype.astype(str) + "]").head(6))
        out["simbad_n"] = len(t)
    except Exception as e: out["simbad"] = "ERR"
    return out
if __name__ == "__main__":
    P = pd.read_csv(sys.argv[1]); rows = []
    for _, p in P.iterrows():
        rows.append({**p.to_dict(), **vet(p.ra, p.dec, p.dm, p.ap)}); print(rows[-1]["ra"], rows[-1]["dec"], {k: rows[-1][k] for k in ["b", "stream", "big_gal", "gal_clusters", "simbad"]}, flush=True)
    pd.DataFrame(rows).to_csv(sys.argv[2], index=False)
