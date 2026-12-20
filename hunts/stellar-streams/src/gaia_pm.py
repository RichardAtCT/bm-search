"""Gaia DR4 proper-motion coherence test for a stream segment (informative vetting stage).
Cones of radius 0.6 deg every 1.0 deg along the segment on the track (phi2 = 0) and on side tracks at
phi2 = +-3 deg (off) and +-6 deg (null-off). Gaia DR4 (GAVO gaia.dr4lite) G < 20.7, ruwe < 1.4, matched to DR11
stars within 1 arcsec for dereddened g, r; isochrone filter at the segment DM; parallax < 1/d_kpc + 3 sigma.
Statistic: max over a 0.4 mas/yr grid of Z = (N_on - a N_off)/sqrt(N_on + a^2 N_off) within 0.6 mas/yr of a cell,
a = (on area)/(off area). The same maximum computed with null-off as 'on' against off gives the null value.
Queries are cached in data/raw/gaia/ with their ADQL text and a timestamp; MAXREC is passed and a result at the
cap is treated as failure."""
import sys, os, json, hashlib, time, io, numpy as np, pandas as pd, healpy as hp, requests
sys.path.insert(0, os.path.dirname(__file__))
from known import gc_points
from track_test import sweeps_for
from iso import FastIso
from build_maps import MASK
URL = "https://dc.g-vo.org/tap/sync"; MAXREC = 200000
CACHE = "/tmp/streams/data/raw/gaia"
ESA = "https://gea.esac.esa.int/tap-server/tap/sync"

def tap(adql, url=URL):
    h = hashlib.sha1(adql.encode()).hexdigest()[:16]; f = f"{CACHE}/{h}.parquet"
    if os.path.exists(f): return pd.read_parquet(f)
    for i in range(10):
        try:
            r = requests.post(url, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=MAXREC, QUERY=adql), timeout=(15, 150))
            if r.status_code == 200 and not r.text.startswith("<"): break
        except requests.RequestException: pass
        time.sleep(min(60, 5*(i+1)))
    else: raise RuntimeError("TAP failed")
    d = pd.read_csv(io.StringIO(r.text))
    if len(d) >= MAXREC: raise RuntimeError("row cap reached: truncated")
    d.to_parquet(f); json.dump(dict(url=url, adql=adql, time=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), rows=len(d)), open(f + ".json", "w"))
    return d

def offset_track(ra1, dec1, ra2, dec2, phi2, step=1.0):
    ra, dec = gc_points(ra1, dec1, ra2, dec2, step); v = hp.ang2vec(ra, dec, lonlat=True)
    a = hp.ang2vec(ra1, dec1, lonlat=True); b = hp.ang2vec(ra2, dec2, lonlat=True); p = np.cross(a, b); p /= np.linalg.norm(p)
    w = np.cos(np.radians(phi2))*v + np.sin(np.radians(phi2))*p[None, :]
    return hp.vec2ang(w, lonlat=True)

def cone_stars(ra, dec, r=0.6):
    q = (f"SELECT source_id, ra, dec, phot_g_mean_mag, parallax, parallax_error, pmra, pmdec, pmra_error, pmdec_error, ruwe "
         f"FROM gaia.dr4lite WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.4f}, {dec:.4f}, {r})) "
         f"AND phot_g_mean_mag < 20.7")
    return tap(q.replace("gaia.dr4lite", "gaiadr4.gaia_source"), ESA) if os.environ.get("GAIA_ESA") else tap(q)

def track_sample(ra1, dec1, ra2, dec2, phi2, dm):
    ras, decs = offset_track(ra1, dec1, ra2, dec2, phi2)
    G = pd.concat([cone_stars(a, b).assign(cone=i) for i, (a, b) in enumerate(zip(ras, decs))]).drop_duplicates("source_id")
    # DR11 photometry
    fs = sweeps_for(G.ra.min() - 1, G.ra.max() + 1, G.dec.min() - 1, G.dec.max() + 1)
    D = pd.concat([pd.read_parquet(f, columns=["ra", "dec", "g", "r", "gerr", "rerr", "maskbits"]) for f in fs])
    D = D[(D.ra > G.ra.min() - 0.01) & (D.ra < G.ra.max() + 0.01) & (D.dec > G.dec.min() - 0.01) & (D.dec < G.dec.max() + 0.01)]
    from scipy.spatial import cKDTree
    vD = hp.ang2vec(D.ra.values, D.dec.values, lonlat=True); vG = hp.ang2vec(G.ra.values, G.dec.values, lonlat=True)
    dist, j = cKDTree(vD).query(vG, distance_upper_bound=np.radians(1/3600))
    ok = np.isfinite(dist); G = G[ok].copy(); M = D.iloc[j[ok]]
    G["g"], G["r"], G["sgr"] = M.g.values, M.r.values, np.hypot(M.gerr.values, M.rerr.values)
    S = FastIso()
    d_kpc = 10**(dm/5 - 2)
    sel = S.select(G.g.values, (G.g - G.r).values, G.sgr.values, dm) & (G.ruwe < 1.4) & \
          (G.parallax - 3*G.parallax_error < 1/d_kpc + 0.05) & np.isfinite(G.pmra)
    area = len(ras) * np.pi * 0.6**2  # approximate (overlapping cones counted once via de-dup -> use cone count)
    return G[sel], len(ras)

def pm_stat(on, off, a, h=0.6, lim=8.0, step=0.2):
    gx = np.arange(-lim, lim + 1e-9, step); best = (-99, 0, 0)
    for x in gx:
        for y in gx:
            n1 = np.sum(np.hypot(on.pmra - x, on.pmdec - y) < h); n0 = np.sum(np.hypot(off.pmra - x, off.pmdec - y) < h)
            z = (n1 - a*n0)/np.sqrt(n1 + a*a*n0) if n1 + n0 > 0 else 0
            if z > best[0]: best = (z, x, y)
    return best

def test(ra1, dec1, ra2, dec2, dm):
    on, n_on = track_sample(ra1, dec1, ra2, dec2, 0.0, dm)
    offs = [track_sample(ra1, dec1, ra2, dec2, s, dm) for s in (-3.0, 3.0)]
    nulls = [track_sample(ra1, dec1, ra2, dec2, s, dm) for s in (-6.0, 6.0)]
    off = pd.concat([o[0] for o in offs]); n_off = sum(o[1] for o in offs)
    z, x, y = pm_stat(on, off, n_on/n_off)
    zn = [pm_stat(nl[0], off, nl[1]/n_off)[0] for nl in nulls]
    return dict(Z_pm=round(float(z), 2), pm=(round(float(x), 2), round(float(y), 2)), Z_null=[round(float(v), 2) for v in zn],
                n_on=len(on), n_off=len(off))

if __name__ == "__main__":
    ra1, dec1, ra2, dec2, dm = map(float, sys.argv[1:6])
    print(test(ra1, dec1, ra2, dec2, dm))
