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

FULL = "https://astroarchive.noirlab.edu/api/retrieve/{m}/"
def get_full(m, path, tries=6):
    if os.path.exists(path): return path
    for i in range(tries):
        try:
            with requests.get(FULL.format(m=m), timeout=(20, 120), stream=True) as r:
                r.raise_for_status()
                with open(path + '.part', 'wb') as fo:
                    for chunk in r.iter_content(1 << 20): fo.write(chunk)
            from astropy.io import fits
            with fits.open(path + '.part') as h: n = len(h)
            if n < 10: raise IOError('few HDUs')
            os.rename(path + '.part', path); return path
        except Exception:
            time.sleep(3*(i+1))
    return None
def get_full_many(md5s, outdir, threads=8):
    """Download whole instcal files (all CCDs); returns {md5: path or None}."""
    os.makedirs(outdir, exist_ok=True)
    with cf.ThreadPoolExecutor(threads) as ex:
        fs = {m: ex.submit(get_full, m, f"{outdir}/{m}.fz") for m in md5s}
        return {m: f.result() for m, f in fs.items()}
