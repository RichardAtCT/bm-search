"""Known-object check for a candidate: IMCCE SkyBoT cone search at the candidate's epoch.
usage: known.py RA DEC MJD [radius_arcmin]
Prints every known small body within the radius with its predicted V, rate and distance."""
import sys, requests, io
import pandas as pd
from astropy.time import Time

def skybot(ra, dec, mjd, rad_arcmin=2.0, loc='807'):
    jd = Time(mjd, format='mjd').jd
    url = ("https://ssp.imcce.fr/webservices/skybot/api/conesearch.php"
           f"?-ep={jd}&-ra={ra}&-dec={dec}&-rd={rad_arcmin/60}&-mime=text&-output=basic&-loc={loc}&-filter=0&-objFilter=111&-refsys=EQJ2000")
    t = requests.get(url, timeout=120).text
    lines = [l for l in t.splitlines() if l and not l.startswith('#')]
    hdr = [l for l in t.splitlines() if l.startswith('# Num')]
    if not lines: return pd.DataFrame()
    cols = [c.strip() for c in hdr[0][2:].split('|')] if hdr else None
    return pd.read_csv(io.StringIO('\n'.join(lines)), sep='|', header=None, names=cols)

if __name__ == '__main__':
    ra, dec, mjd = map(float, sys.argv[1:4]); r = float(sys.argv[4]) if len(sys.argv) > 4 else 2.0
    print(skybot(ra, dec, mjd, r).to_string())
