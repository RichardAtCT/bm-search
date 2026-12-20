"""Fetch Gaia DR4 astrometry (G < 21) for every nside-16 HEALPix pixel of the DR11 search area (|b| > 28 deg,
touching a needed sweep), from the ESA archive (gaiadr4.gaia_source), one sync query per pixel via the source_id
HEALPix range (level-12 nest index = source_id // 2**35). Cached in data/raw/gaia_dr4/p16_<pix>.csv.gz with a
.meta.json holding the query text, service URL and UTC timestamp. Never re-queries a cached pixel."""
import os, sys, re, json, time, gzip, datetime, numpy as np, healpy as hp, requests
from multiprocessing.pool import ThreadPool
from astropy.coordinates import SkyCoord; import astropy.units as u
ESA = "https://gea.esac.esa.int/tap-server/tap/sync"
OUT = "/tmp/streams/data/raw/gaia_dr4"; NS = 16
boxes = []
for s in open("/tmp/streams/config/sweeps_needed.txt").read().split() + open("/tmp/streams/config/sweeps_dev.txt").read().split():
    m = re.search(r"sweep-(\d{3})([mp])(\d{3})-(\d{3})([mp])(\d{3})", s)
    boxes.append((int(m[1]), int(m[4]), int(m[3])*(-1 if m[2]=="m" else 1), int(m[6])*(-1 if m[5]=="m" else 1)))
# fine grid to find nside-16 pixels touched by sweep boxes
ra, dec = np.meshgrid(np.arange(0, 360, 0.25), np.arange(-89.9, 90, 0.25)); ra, dec = ra.ravel(), dec.ravel()
ins = np.zeros(len(ra), bool)
for a0, a1, d0, d1 in boxes: ins |= (ra >= a0) & (ra < a1) & (dec >= d0) & (dec < d1)
b = SkyCoord(ra*u.deg, dec*u.deg).galactic.b.deg
pix = np.unique(hp.ang2pix(NS, ra[ins & (np.abs(b) > 28)], dec[ins & (np.abs(b) > 28)], lonlat=True, nest=True))
COLS = "source_id, ra, dec, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, pmra_pmdec_corr, ruwe, phot_g_mean_mag"
CAP = 3000000   # MAXREC sent with the query (ESA default sync limit is 50,000): a capped answer is split into the 4 child pixels (one level deeper)
def one(p, lev=4):
    f = f"{OUT}/p16_{p}.csv.gz" if lev == 4 else f"{OUT}/l{lev}_{p}.csv.gz"
    if os.path.exists(f): return 0
    k = 4**(12 - lev) * 2**35   # level-12 pixels per level-lev pixel times 2**35
    q = f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE source_id >= {p*k} AND source_id < {(p+1)*k} AND phot_g_mean_mag < 21"
    for i in range(6):
        try:
            r = requests.post(ESA, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q, MAXREC=CAP), timeout=1800)
            if r.status_code == 200 and r.text.startswith("source_id"): break
        except Exception as e: r = None
        time.sleep(30*(i+1))
    else:
        print("FAIL", p, flush=True); return 0
    if r.text.count("\n") - 1 >= CAP:
        return sum(one(4*p + c, lev + 1) for c in range(4))
    gzip.open(f + ".tmp", "wt").write(r.text); os.replace(f + ".tmp", f)
    json.dump(dict(query=q, service=ESA, utc=datetime.datetime.now(datetime.timezone.utc).isoformat(), rows=r.text.count("\n") - 1), open(f + ".meta.json", "w"))
    print(lev, p, r.text.count("\n") - 1, flush=True); return 1
if __name__ == "__main__":
    print(len(pix), "nside-16 pixels", flush=True)
    # development region (RA 300-30, Dec -65..-20) first
    pra, pdec = hp.pix2ang(NS, pix, nest=True, lonlat=True)
    dev = ((pra >= 295) | (pra < 35)) & (pdec >= -70) & (pdec <= -15)
    order = list(pix[dev]) + list(pix[~dev])
    with ThreadPool(int(os.environ.get("NTH", 6))) as tp: list(tp.imap_unordered(one, order))
    print("DONE", flush=True)
