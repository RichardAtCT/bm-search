"""Download LS DR11 PSF-type sources per nside-32 NEST HEALPix pixel from Data Lab, cached.
Usage: python fetch.py pixlist.txt [nthreads]
Cache: data/raw/ls11/n32_<pix>.parquet + .json (query text, UTC timestamp, rows)."""
import sys, os, json, time, datetime, threading, queue
sys.path.insert(0, os.path.dirname(__file__)); from dlq import query
RAW = os.environ.get("MWS_RAW", "/tmp/mws/data/raw/ls11")
os.makedirs(RAW, exist_ok=True)
Q = """SELECT ra, dec, dered_mag_g AS g, dered_mag_r AS r, snr_g, snr_r, maskbits
FROM ls_dr11.tractor WHERE nest4096 BETWEEN {lo} AND {hi} AND type='PSF'
AND dered_mag_g < 24.2 AND dered_mag_r < 24.0 AND snr_g > 3 AND snr_r > 3
AND g_r > -0.6 AND g_r < 1.4"""
def fetch(p):
    out = f"{RAW}/n32_{p}.parquet"
    if os.path.exists(out): return "cached"
    q = Q.format(lo=p*16384, hi=(p+1)*16384-1); t = time.time()
    d = query(q)
    d = d.astype({c: "float32" for c in ["g", "r", "snr_g", "snr_r"]})
    d.to_parquet(out + ".tmp"); os.replace(out + ".tmp", out)
    json.dump(dict(query=q, utc=datetime.datetime.now(datetime.timezone.utc).isoformat(), rows=len(d), secs=round(time.time()-t, 1)),
              open(f"{RAW}/n32_{p}.json", "w"))
    return f"{len(d)} rows {time.time()-t:.0f}s"
if __name__ == "__main__":
    pix = [int(x) for x in open(sys.argv[1]).read().split()]
    nt = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    qq = queue.Queue(); [qq.put(p) for p in pix]
    def worker():
        while True:
            try: p = qq.get_nowait()
            except queue.Empty: return
            try: print(p, fetch(p), flush=True)
            except Exception as e: print(p, "ERROR", str(e)[:200], flush=True)
    th = [threading.Thread(target=worker) for _ in range(nt)]; [t.start() for t in th]; [t.join() for t in th]
