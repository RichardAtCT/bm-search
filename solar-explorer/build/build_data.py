#!/usr/bin/env python3
"""Pack MPC orbit files into compact binary chunks for the Solar System explorer.

Inputs (cached; download once, never re-fetch unless asked):
  MPCORB.DAT.gz  https://minorplanetcenter.net/iau/MPCORB/MPCORB.DAT.gz
  CometEls.txt   https://minorplanetcenter.net/iau/MPCORB/CometEls.txt
Column layout: https://minorplanetcenter.net/iau/info/MPOrbitFormat.html

Output (in OUT):
  meta.json            epoch, chunk list, class names and counts
  orb_NN.bin           columnar records, objects sorted by H (brightest first)
  names_NN.txt         readable designations, one per line, same order
  comets.json          comet elements (perihelion form)

Record layout per chunk of N objects (all little endian, columnar; in the PNG each
multi-byte column is stored byte-plane shuffled: all byte 0s, then all byte 1s, ...):
  a      float32[N]  semimajor axis, au
  e      float32[N]  eccentricity (e < 1 only)
  M      float32[N]  mean anomaly at meta.epoch_jd, degrees (float: 16 bits is too coarse for e ~ 0.85)
  i      uint16[N]   i / 180 * 65535
  node   uint16[N]   Omega / 360 * 65536
  peri   uint16[N]   omega / 360 * 65536
  H      uint8[N]    (H + 2) * 8, clipped to 0..255
  cls    uint8[N]    low 5 bits class id, bit 5 PHA, bit 6 NEO, bit 7 single-opposition
  U      uint8[N]    uncertainty 0-9, 10 = e assumed / other, 11 = blank
  nopp   uint8[N]    number of oppositions, capped at 255
Angles are J2000 ecliptic, heliocentric, as in MPCORB.
"""
import gzip, json, math, os, struct, sys, zlib
from pathlib import Path
import numpy as np

RAW = Path(sys.argv[1] if len(sys.argv) > 1 else "/tmp/sse/raw")
OUT = Path(sys.argv[2] if len(sys.argv) > 2 else "/tmp/sse/site/data")
CHUNK = 200_000
K_DEG_DAY = 0.9856076686  # Gaussian constant in deg/day for a=1 au

CLASSES = [
    ("neo", "Near-Earth object"),
    ("marsx", "Mars-crosser"),
    ("hungaria", "Hungaria"),
    ("mb_in", "Inner main belt"),
    ("mb_mid", "Middle main belt"),
    ("mb_out", "Outer main belt"),
    ("hilda", "Hilda"),
    ("trojan", "Jupiter trojan"),
    ("centaur", "Centaur"),
    ("kbo", "Kuiper belt"),
    ("sdo", "Scattered disc"),
    ("detached", "Detached / sednoid"),
    ("other", "Other"),
]
CID = {k: n for n, (k, _) in enumerate(CLASSES)}


def png_pack(data: bytes, width=4096) -> bytes:
    """Wrap raw bytes as an 8-bit greyscale PNG (filter 0 on every row).

    The artifact host serves images but not .bin files, so binary data ships as PNG and the
    page inflates the IDAT stream itself (DecompressionStream), never through a canvas.
    """
    h = max(1, -(-len(data) // width))
    data = data + b"\0" * (h * width - len(data))
    raw = b"".join(b"\0" + data[r * width:(r + 1) * width] for r in range(h))
    def chunk(t, d):
        return struct.pack(">I", len(d)) + t + d + struct.pack(">I", zlib.crc32(t + d) & 0xFFFFFFFF)
    return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", width, h, 8, 0, 0, 0, 0))
            + chunk(b"IDAT", zlib.compress(raw, 9)) + chunk(b"IEND", b""))


def unpack_epoch(s):
    cent = {"I": 1800, "J": 1900, "K": 2000}[s[0]]
    year = cent + int(s[1:3])
    def v(c):
        return int(c) if c.isdigit() else ord(c) - 55  # A=10
    return year, v(s[3]), v(s[4])


def jd(y, m, d):
    if m <= 2:
        y -= 1; m += 12
    A = y // 100; B = 2 - A + A // 4
    return int(365.25 * (y + 4716)) + int(30.6001 * (m + 1)) + d + B - 1524.5


def classify(a, e, i, q, Q, mpc_type):
    """Dynamical class from osculating elements (approximate cuts)."""
    if q < 1.3:
        return CID["neo"]
    if q < 1.666 and a < 3.2:
        return CID["marsx"]
    if mpc_type == 6 or (1.78 < a < 2.0 and e < 0.18 and i > 16):
        return CID["hungaria"]
    if 2.0 <= a < 2.5:
        return CID["mb_in"]
    if 2.5 <= a < 2.82:
        return CID["mb_mid"]
    if 2.82 <= a < 3.7:
        return CID["mb_out"]
    if 3.7 <= a < 4.2:
        return CID["hilda"]
    if 4.9 < a < 5.5 and e < 0.3:
        return CID["trojan"]
    if 5.5 <= a < 30.1:
        return CID["centaur"]
    if a >= 30.1:
        if q > 50 or (q > 40 and a > 50):
            return CID["detached"]
        if a < 50 and q > 30:
            return CID["kbo"]
        return CID["sdo"]
    return CID["other"]


def parse_mpcorb(path):
    rows = []
    started = False
    with gzip.open(path, "rt", encoding="latin-1") as f:
        for line in f:
            if not started:
                if line.startswith("-----"):
                    started = True
                continue
            if len(line) < 104 or not line[0:7].strip():
                continue
            try:
                H = float(line[8:13]) if line[8:13].strip() else 99.0
                ep = line[20:25]
                M = float(line[26:35]); w = float(line[37:46]); node = float(line[48:57])
                inc = float(line[59:68]); e = float(line[70:79]); a = float(line[92:103])
            except ValueError:
                continue
            U = line[105] if len(line) > 105 else " "
            nopp = int(line[123:126]) if line[123:126].strip().isdigit() else 0
            flags = int(line[161:165], 16) if len(line) > 165 and line[161:165].strip() else 0
            name = line[166:194].strip() if len(line) > 166 else line[0:7]
            rows.append((a, e, inc, node, w, M, H, ep, U, nopp, flags, name))
    return rows


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = parse_mpcorb(RAW / "MPCORB.DAT.gz")
    print("parsed", len(rows))
    epochs = {}
    for r in rows:
        epochs[r[7]] = epochs.get(r[7], 0) + 1
    main_ep = max(epochs, key=epochs.get)
    T0 = jd(*unpack_epoch(main_ep))
    ep_cache = {k: jd(*unpack_epoch(k)) for k in epochs}

    n = len(rows)
    a = np.empty(n, np.float32); e = np.empty(n); inc = np.empty(n); node = np.empty(n)
    peri = np.empty(n); M = np.empty(n); H = np.empty(n); cls = np.zeros(n, np.uint8)
    U = np.empty(n, np.uint8); nopp = np.empty(n, np.uint8); names = []
    skipped = 0
    k = 0
    for r in rows:
        ra, re_, ri, rn, rw, rM, rH, rep, rU, rnopp, rflags, rname = r
        if not (0 < ra < 1e5) or not (0 <= re_ < 1):
            skipped += 1
            continue
        nmot = K_DEG_DAY / ra ** 1.5
        M0 = (rM + nmot * (T0 - ep_cache[rep])) % 360.0
        q = ra * (1 - re_); Q = ra * (1 + re_)
        c = classify(ra, re_, ri, q, Q, rflags & 63)
        if rflags & 32768:
            c |= 32
        if rflags & 2048 or q < 1.3:
            c |= 64
        if rnopp <= 1:
            c |= 128
        a[k] = ra; e[k] = re_; inc[k] = ri; node[k] = rn; peri[k] = rw; M[k] = M0; H[k] = rH
        cls[k] = c
        U[k] = int(rU) if rU.isdigit() else (11 if rU == " " else 10)
        nopp[k] = min(rnopp, 255)
        names.append(rname)
        k += 1
    a, e, inc, node, peri, M, H, cls, U, nopp = (x[:k] for x in (a, e, inc, node, peri, M, H, cls, U, nopp))
    print("kept", k, "skipped", skipped)

    order = np.argsort(H, kind="stable")
    names = [names[j] for j in order]
    a, e, inc, node, peri, M, H, cls, U, nopp = (x[order] for x in (a, e, inc, node, peri, M, H, cls, U, nopp))

    enc = {
        "a": a.astype("<f4"),
        "e": e.astype("<f4"),
        "M": M.astype("<f4"),
        "i": np.clip(np.round(inc / 180 * 65535), 0, 65535).astype("<u2"),
        "node": (np.round(node / 360 * 65536) % 65536).astype("<u2"),
        "peri": (np.round(peri / 360 * 65536) % 65536).astype("<u2"),
        "H": np.clip(np.round((H + 2) * 8), 0, 255).astype("u1"),
        "cls": cls, "U": U, "nopp": nopp,
    }
    chunks = []
    for ci, s in enumerate(range(0, k, CHUNK)):
        sl = slice(s, min(s + CHUNK, k))
        cnt = sl.stop - sl.start
        buf = b"".join(enc[f][sl].tobytes() for f in ("a", "e", "M", "i", "node", "peri", "H", "cls", "U", "nopp"))
        # byte-plane shuffle of each multi-byte column (like HDF5's shuffle filter): deflates ~2x better
        shuf = b"".join(np.ascontiguousarray(enc[f][sl]).view(np.uint8).reshape(cnt, -1).T.tobytes()
                        for f in ("a", "e", "M", "i", "node", "peri", "H", "cls", "U", "nopp"))
        nb = ("\n".join(names[sl]) + "\n").encode("utf-8")
        po, pn = png_pack(shuf), png_pack(nb)
        (OUT / f"orb_{ci:02d}.png").write_bytes(po)
        (OUT / f"names_{ci:02d}.png").write_bytes(pn)
        chunks.append({"n": cnt, "orb": f"orb_{ci:02d}.png", "names": f"names_{ci:02d}.png",
                       "bytes": len(buf), "orb_png": len(po), "names_bytes": len(nb), "names_png": len(pn),
                       "Hmax": float(H[sl.stop - 1])})

    famous = []
    want = ["(1) Ceres", "(2) Pallas", "(4) Vesta", "(10) Hygiea", "(16) Psyche", "(433) Eros", "(624) Hektor",
            "(2060) Chiron", "(99942) Apophis", "(101955) Bennu", "(162173) Ryugu", "(65803) Didymos",
            "(134340) Pluto", "(136199) Eris", "(136108) Haumea", "(136472) Makemake", "(225088) Gonggong",
            "(50000) Quaoar", "(90377) Sedna", "(90482) Orcus", "(486958) Arrokoth", "2012 VP113",
            "(541132) Leleakuhonua", "2023 KQ14", "(3200) Phaethon", "(617) Patroclus"]
    idx = {nm: j for j, nm in enumerate(names)}
    import unicodedata
    def fold(x):
        return unicodedata.normalize("NFKD", x).encode("ascii", "ignore").decode()
    fidx = {fold(nm): j for nm, j in idx.items()}
    for w in want:
        j = idx.get(w, fidx.get(w))
        if j is None:
            j = next((jj for nm, jj in fidx.items() if nm.endswith(" " + w) or nm.startswith(w)), None)
        if j is None:
            print("famous not found:", w); continue
        famous.append({"name": names[j], "g": int(j)})

    counts = {key: int(np.sum((cls & 31) == j)) for j, (key, _) in enumerate(CLASSES)}
    comets = parse_comets(RAW / "CometEls.txt")
    fetched = (RAW / "MPCORB.fetched").read_text().strip() if (RAW / "MPCORB.fetched").exists() else ""
    meta = {
        "epoch_jd": T0, "epoch_packed": main_ep, "count": int(k), "skipped": skipped,
        "classes": [{"key": key, "label": lab, "count": counts[key]} for key, lab in CLASSES],
        "pha": int(np.sum(cls & 32 > 0)), "neo": int(np.sum(cls & 64 > 0)),
        "single_opp": int(np.sum(cls & 128 > 0)), "comets": len(comets),
        "chunks": chunks, "famous": famous, "github": os.environ.get("ORRERY_REPO", ""), "source": "MPC MPCORB.DAT + CometEls.txt", "fetched": fetched,
    }
    (OUT / "meta.json").write_text(json.dumps(meta, indent=1))
    (OUT / "comets.json").write_text(json.dumps(comets, separators=(",", ":")))
    print(json.dumps({x: meta[x] for x in ("count", "pha", "neo", "single_opp", "comets")}), counts)


def parse_comets(path):
    """CometEls.txt: perihelion-form elements. Columns per MPC 'Orbital elements for software' doc."""
    out = []
    for line in open(path, encoding="latin-1"):
        if len(line) < 100:
            continue
        try:
            y = int(line[14:18]); m = int(line[19:21]); d = float(line[22:29])
            q = float(line[30:39]); e = float(line[41:49]); w = float(line[51:59])
            node = float(line[61:69]); inc = float(line[71:79])
        except ValueError:
            continue
        try:
            H = float(line[91:95])
        except ValueError:
            H = None
        name = line[102:158].strip()
        out.append({"n": name, "tp": round(jd(y, m, 0) + d, 5), "q": q, "e": e,
                    "i": inc, "node": node, "w": w, "H": H})
    return out


if __name__ == "__main__":
    main()
