"""One effective-PSF table per SPHEREx collection and detector -> data/raw/spherex/epsf.npz. The tables are fixed calibrations."""
from pathlib import Path
import s3fs,numpy as np,urllib.request as r,csv,io
from astropy.io import fits
fs=s3fs.S3FileSystem(anon=True); out={}
for c in("spherex_dr1","spherex_qr3"):
    rows=list(csv.DictReader(io.StringIO(r.urlopen(f"https://irsa.ipac.caltech.edu/SIA?COLLECTION={c}&POS=circle+70.8427+-8.6339+0.0005&RESPONSEFORMAT=CSV&MAXREC=2000",timeout=100).read().decode())))
    for det in range(1,7):
        for z,x in enumerate([q for q in rows if q['energy_bandpassname']==f'SPHEREx-D{det}'][::40][:2]):
            with fits.open(fs.open("nasa-irsa-spherex/"+x['access_url'].split('ibe/data/spherex/')[1],'rb')) as h:
                e=h['EPSF']; d=e.data
                print(c,det,[s for s in map(str,e.header['HISTORY']) if 'source' in s], np.asarray(d['EPSF']).shape, e.header['OVSMPX'], round(float(d['EPSF'][200].sum()),3), round(float(d['EPSF'][200].max()),3))
                if z==0: out[f"{c}_{det}"]=np.asarray(d['EPSF'],'f8');out[f"{c}_{det}_x"]=np.asarray(d['XCENTER'],float);out[f"{c}_{det}_y"]=np.asarray(d['YCENTER'],float)
                else: print('   same table across files:',np.array_equal(out[f"{c}_{det}"],np.asarray(d['EPSF'],'f8')))
                if c=='spherex_dr1' and det==1 and z==0: print({k:v for k,v in h[2].header.items() if k.startswith('MP_') or 'BIT' in k})
np.savez(Path(__file__).resolve().parents[2] / 'data/raw/spherex/epsf.npz',**out)
