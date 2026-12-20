"""Reduce one LS DR11 south sweep to PSF-type stars for the stream matched filter (v2, deeper search).
Keeps dereddened AB g, r (22.5-2.5log10(flux/MW_TRANSMISSION)), their errors, EBV, MASKBITS, NOBS,
and the Gaia DR3 astrometry the sweep carries for Gaia-matched sources (REF_CAT 'G2'):
REF_ID (DR3 source_id), parallax, pmra, pmdec (mas, mas/yr) and their inverse variances, Gaia G."""
import sys, os, numpy as np, pandas as pd, healpy as hp, fitsio
src, out = sys.argv[1], sys.argv[2]
cols = ["TYPE", "RA", "DEC", "FLUX_G", "FLUX_R", "FLUX_IVAR_G", "FLUX_IVAR_R", "MW_TRANSMISSION_G", "MW_TRANSMISSION_R",
        "EBV", "MASKBITS", "NOBS_G", "NOBS_R", "REF_CAT", "REF_ID", "GAIA_PHOT_G_MEAN_MAG", "PARALLAX", "PARALLAX_IVAR",
        "PMRA", "PMRA_IVAR", "PMDEC", "PMDEC_IVAR"]
t = fitsio.read(src, columns=cols, ext=1)
typ = np.char.strip(t["TYPE"].astype(str))
fg, fr = t["FLUX_G"].astype(float), t["FLUX_R"].astype(float)
ig, ir = t["FLUX_IVAR_G"].astype(float), t["FLUX_IVAR_R"].astype(float)
with np.errstate(all="ignore"):
    g = 22.5 - 2.5*np.log10(fg/t["MW_TRANSMISSION_G"]); r = 22.5 - 2.5*np.log10(fr/t["MW_TRANSMISSION_R"])
    sg = fg*np.sqrt(ig); sr = fr*np.sqrt(ir)
    m = (typ == "PSF") & (sg > 3) & (sr > 3) & (g < 24.0) & (g > 14.0) & (g - r > -0.6) & (g - r < 1.4)
x = t[m]
rc = np.char.strip(x["REF_CAT"].astype(str)); isg = np.char.startswith(rc, "G")
d = pd.DataFrame(dict(ra=x["RA"].astype("f8"), dec=x["DEC"].astype("f8"), g=g[m].astype("f4"), r=r[m].astype("f4"),
                      gerr=(1.0857/sg[m]).astype("f4"), rerr=(1.0857/sr[m]).astype("f4"), ebv=x["EBV"].astype("f4"),
                      maskbits=x["MASKBITS"].astype("i4"), nobs_g=x["NOBS_G"].astype("i2"), nobs_r=x["NOBS_R"].astype("i2"),
                      gaia_id=np.where(isg, x["REF_ID"], 0).astype("i8"), gaia_g=np.where(isg, x["GAIA_PHOT_G_MEAN_MAG"], np.nan).astype("f4"),
                      plx=np.where(isg, x["PARALLAX"], np.nan).astype("f4"), plx_ivar=np.where(isg, x["PARALLAX_IVAR"], 0).astype("f4"),
                      pmra=np.where(isg, x["PMRA"], np.nan).astype("f4"), pmra_ivar=np.where(isg, x["PMRA_IVAR"], 0).astype("f4"),
                      pmdec=np.where(isg, x["PMDEC"], np.nan).astype("f4"), pmdec_ivar=np.where(isg, x["PMDEC_IVAR"], 0).astype("f4")))
d["p32"] = hp.ang2pix(32, d.ra.values, d.dec.values, lonlat=True, nest=True).astype("i4")
d.to_parquet(out + ".tmp"); os.replace(out + ".tmp", out)
print(os.path.basename(src), len(t), len(d), int(isg.sum()), sorted(set(rc.tolist())))
