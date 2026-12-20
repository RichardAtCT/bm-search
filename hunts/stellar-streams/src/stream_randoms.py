"""Stream an LS DR11 south randoms file over HTTP and reduce it to per-pixel (nside 512, nest) counts:
all randoms, and randoms with no masking bits (1 BRIGHT, 12 GALAXY, 13 CLUSTER) and with NOBS_G,R>0,
plus sums of PSFSIZE_G/R (seeing), PSFDEPTH_G/R (ivar -> later mag) and EBV for depth/dust maps. Never stores the 23 GB file."""
import sys, io, numpy as np, requests, healpy as hp
from astropy.io import fits
url, out = sys.argv[1], sys.argv[2]
NSIDE = 512
head = requests.get(url, headers={"Range": "bytes=0-200000"}, timeout=120).content
# locate end of second header
blocks = [head[i:i+2880] for i in range(0, len(head), 2880)]
ends = [i for i, b in enumerate(blocks) if b"END" + b" "*77 in [b[j:j+80] for j in range(0, 2880, 80)]]
data_start = (ends[1] + 1) * 2880
h = fits.Header.fromstring(b"".join(blocks[ends[0]+1:ends[1]+1]).decode())
nrow, rowlen = h["NAXIS2"], h["NAXIS1"]
# build dtype
fmt = {"I": ">i2", "J": ">i4", "K": ">i8", "E": ">f4", "D": ">f8", "B": "u1"}
names, formats = [], []
for k in range(1, h["TFIELDS"] + 1):
    tf = h[f"TFORM{k}"].strip(); n = int(tf[:-1]) if tf[:-1] else 1; c = tf[-1]
    names.append(h[f"TTYPE{k}"].strip())
    formats.append(f"S{n}" if c == "A" else (fmt[c] if n == 1 else (str(n) + fmt[c])))
dt = np.dtype({"names": names, "formats": formats})
assert dt.itemsize == rowlen, (dt.itemsize, rowlen)
npix = hp.nside2npix(NSIDE)
acc = {k: np.zeros(npix) for k in ["n_all", "n_ok", "dg", "dr", "ebv", "sg", "sr"]}

buf = b""; done = 0
while done < nrow:   # reconnect from the first unprocessed row if the connection breaks
    try:
        r = requests.get(url, headers={"Range": f"bytes={data_start + done*rowlen}-{data_start + nrow*rowlen - 1}"}, stream=True, timeout=(30, 600))
        buf = b""
        for piece in r.iter_content(chunk_size=8 * 1024 * 1024):
            buf += piece
            n = len(buf) // rowlen
            if n < 200000 and done + n < nrow: continue
            a = np.frombuffer(buf[:n*rowlen], dtype=dt); buf = buf[n*rowlen:]; done += n
            p = hp.ang2pix(NSIDE, a["RA"], a["DEC"], lonlat=True, nest=True)
            ok = ((a["MASKBITS"] & ((1 << 1) | (1 << 12) | (1 << 13))) == 0) & (a["NOBS_G"] > 0) & (a["NOBS_R"] > 0)
            np.add.at(acc["n_all"], p, 1); np.add.at(acc["n_ok"], p[ok], 1)
            with np.errstate(all="ignore"):
                dg = np.where(a["PSFDEPTH_G"] > 0, 22.5 - 2.5*np.log10(5/np.sqrt(a["PSFDEPTH_G"])), 0)
                dr = np.where(a["PSFDEPTH_R"] > 0, 22.5 - 2.5*np.log10(5/np.sqrt(a["PSFDEPTH_R"])), 0)
            np.add.at(acc["dg"], p[ok], dg[ok]); np.add.at(acc["dr"], p[ok], dr[ok]); np.add.at(acc["ebv"], p[ok], a["EBV"][ok]); np.add.at(acc["sg"], p[ok], a["PSFSIZE_G"][ok]); np.add.at(acc["sr"], p[ok], a["PSFSIZE_R"][ok])
            print(done, nrow, flush=True)
    except Exception as e:
        print("reconnect after", done, repr(e)[:120], flush=True); import time; time.sleep(20)
np.savez(out, **acc)
print("DONE", done)
