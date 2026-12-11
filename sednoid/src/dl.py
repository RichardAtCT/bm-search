"""Download one CCD HDU from many DECam instcal exposures (NOIRLab Astro Data Archive)."""
import os, requests, concurrent.futures as cf, time
URL = "https://astroarchive.noirlab.edu/api/retrieve/{m}/?hdus=0,{h}"
def get(m, h, path, tries=6):
    if os.path.exists(path) and os.path.getsize(path) > 100000: return path
    for i in range(tries):
        try:
            r = requests.get(URL.format(m=m, h=h), timeout=(20, 90)); r.raise_for_status()
            if len(r.content) < 100000: raise IOError('short')
            open(path + '.part', 'wb').write(r.content); os.rename(path + '.part', path); return path
        except Exception as e:
            time.sleep(3*(i+1))
    return None
def get_many(md5s, hdu, outdir, threads=16):
    os.makedirs(outdir, exist_ok=True)
    with cf.ThreadPoolExecutor(threads) as ex:
        fs = [ex.submit(get, m, hdu, f"{outdir}/{m}_{hdu:02d}.fits.fz") for m in md5s]
        return [f.result() for f in fs]
