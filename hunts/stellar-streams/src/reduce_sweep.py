"""Reduce one LS DR11 south sweep to PSF-type stars for the stream matched filter.
Keeps dereddened AB g, r (22.5-2.5log10(flux/MW_TRANSMISSION)), their errors, EBV, MASKBITS, NOBS."""
import sys, os, numpy as np, pandas as pd, healpy as hp
from astropy.io import fits
src, out = sys.argv[1], sys.argv[2]
with fits.open(src, memmap=True) as h:
    t = h[1].data
    typ = np.char.strip(np.asarray(t["TYPE"]).astype(str))
    fg, fr = np.asarray(t["FLUX_G"], float), np.asarray(t["FLUX_R"], float)
    ig, ir = np.asarray(t["FLUX_IVAR_G"], float), np.asarray(t["FLUX_IVAR_R"], float)
    tg, tr = np.asarray(t["MW_TRANSMISSION_G"], float), np.asarray(t["MW_TRANSMISSION_R"], float)
    with np.errstate(all="ignore"):
        g = 22.5 - 2.5*np.log10(fg/tg); r = 22.5 - 2.5*np.log10(fr/tr)
        sg = fg*np.sqrt(ig); sr = fr*np.sqrt(ir)
        m = (typ == "PSF") & (sg > 3) & (sr > 3) & (g < 24.0) & (g > 14.0) & (g - r > -0.6) & (g - r < 1.4)
    idx = np.nonzero(m)[0]
    d = pd.DataFrame(dict(ra=np.asarray(t["RA"])[idx].astype("f8"), dec=np.asarray(t["DEC"])[idx].astype("f8"),
                          g=g[idx].astype("f4"), r=r[idx].astype("f4"),
                          gerr=(1.0857/sg[idx]).astype("f4"), rerr=(1.0857/sr[idx]).astype("f4"),
                          ebv=np.asarray(t["EBV"])[idx].astype("f4"),
                          maskbits=np.asarray(t["MASKBITS"])[idx].astype("i4"),
                          nobs_g=np.asarray(t["NOBS_G"])[idx].astype("i2"), nobs_r=np.asarray(t["NOBS_R"])[idx].astype("i2")))
d["p32"] = hp.ang2pix(32, d.ra.values, d.dec.values, lonlat=True, nest=True).astype("i4")
d.to_parquet(out + ".tmp"); os.replace(out + ".tmp", out)
print(os.path.basename(src), len(t), len(d))
