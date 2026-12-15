import sys, time; sys.path.insert(0,'/tmp/mws/src'); from dlq import query
import healpy as hp
p = hp.ang2pix(32, 53.95, -54.05, lonlat=True, nest=True)  # Reticulum II
lo, hi = p*16384, (p+1)*16384-1
t=time.time()
q=f"""SELECT ra,dec,dered_mag_g g,dered_mag_r r,dered_mag_i i, snr_g, snr_r, ebv, maskbits, nobs_g, nobs_r
FROM ls_dr11.tractor WHERE nest4096 BETWEEN {lo} AND {hi} AND type='PSF' AND dered_mag_g < 24.5 AND snr_r > 3"""
d=query(q); print(p, len(d), time.time()-t); d.to_parquet('/tmp/mws/data/raw/test_ret2.parquet'); print(d.describe().T)
