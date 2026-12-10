"""Write a synthetic data set so the whole pipeline can run offline (`make demo`).

It fills the same caches the real queries would (data/raw/catwise, data/raw/gaia,
data/raw/refs, data/external), with the exact query text, so the pipeline code
path is identical. The numbers mean nothing astrophysically; they exist to test
the plumbing: units, epochs, cut logic, scoring and the miss reasons.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

import common as C

FIELD = {"role": "dev", "ra_deg": 160.0, "dec_deg": 45.0, "radius_deg": 3.0, "note": "synthetic"}


def random_in_cap(rng, n, field):
    r = np.radians(field["radius_deg"]) * np.sqrt(rng.uniform(0, 1, n))
    pa = rng.uniform(0, 2 * np.pi, n)
    ra, dec = C.propagate(np.full(n, field["ra_deg"]), np.full(n, field["dec_deg"]),
                          np.degrees(r) * 3600 * np.sin(pa), np.degrees(r) * 3600 * np.cos(pa), 1.0)
    return ra, dec


def sig_pm(w2):
    return 0.008 * 10 ** (0.3 * (np.asarray(w2) - 12))


def designation(ra, dec):
    h = ra / 15
    hh, mm = int(h), int((h % 1) * 60)
    ss = ((h * 60) % 1) * 60
    sgn = "+" if dec >= 0 else "-"
    d = abs(dec)
    dd, dm = int(d), int((d % 1) * 60)
    ds = ((d * 60) % 1) * 60
    return f"J{hh:02d}{mm:02d}{int(ss * 100) / 100:05.2f}{sgn}{dd:02d}{dm:02d}{int(ds * 10) / 10:04.1f}"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="demo")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    root = (C.REPO / args.out).resolve()
    os.environ["BM_DATA"] = str(root / "data")
    rng = np.random.default_rng(args.seed)
    (root).mkdir(parents=True, exist_ok=True)
    (root / "fields.yaml").write_text(yaml.safe_dump({"status": "synthetic", "fields": {"dev": FIELD}}))
    field = dict(FIELD, name="dev")
    cfg = C.load_pipeline_config()
    jy_cw = float(C.mjd_to_jyear(cfg["epochs"]["catwise_mjd"]))

    # ---- ordinary stars
    n = 40000
    ra, dec = random_in_cap(rng, n, field)
    w2 = rng.uniform(9, 17.5, n)
    stars = pd.DataFrame({"ra": ra, "dec": dec, "w2": w2, "w1w2": rng.normal(0.02, 0.08, n),
                          "pm": np.abs(rng.normal(0, 0.02, n)), "kind": "star"})
    # a few CatWISE astrometry failures: large fake motion, Gaia says static
    k = 25
    ra, dec = random_in_cap(rng, k, field)
    bad = pd.DataFrame({"ra": ra, "dec": dec, "w2": rng.uniform(13, 16, k), "w1w2": rng.uniform(0.4, 1.0, k),
                        "pm": 0.005, "fake_pm": rng.uniform(0.15, 0.5, k), "kind": "bad_astrometry"})

    # ---- ultracool dwarfs
    m = 80
    ra, dec = random_in_cap(rng, m, field)
    cls = rng.choice(["L", "T", "Y"], m, p=[0.6, 0.35, 0.05])
    sub = rng.integers(0, 9, m)
    w1w2 = np.where(cls == "L", 0.3 + 0.08 * sub, np.where(cls == "T", 0.8 + 0.2 * sub, 3.0))
    ucd = pd.DataFrame({"ra": ra, "dec": dec, "w2": rng.uniform(10.5, 17.5, m),
                        "w1w2": w1w2 + rng.normal(0, 0.05, m),
                        "pm": np.exp(rng.uniform(np.log(0.03), np.log(1.5), m)), "kind": "ucd",
                        "cls": cls, "spt": [f"{c}{s}" for c, s in zip(cls, sub)]})
    ucd["in_ucs"] = rng.uniform(0, 1, m) < 0.6
    ucd["in_byw"] = (~ucd["in_ucs"] & (rng.uniform(0, 1, m) < 0.7)) | (ucd["in_ucs"] & (rng.uniform(0, 1, m) < 0.2))
    ucd["flagged"] = rng.uniform(0, 1, m) < 0.06
    ucd["blend"] = rng.uniform(0, 1, m) < 0.04
    ucd["in_gaia"] = (ucd["cls"] == "L") & (ucd["w2"] < 12.5)

    allsrc = pd.concat([stars, bad, ucd], ignore_index=True)
    N = len(allsrc)
    pa = rng.uniform(0, 2 * np.pi, N)
    pm_true = allsrc["pm"].to_numpy()
    pm_cat = np.where(allsrc["kind"] == "bad_astrometry", allsrc.get("fake_pm", 0).fillna(0), pm_true)
    s = sig_pm(allsrc["w2"])
    allsrc["pmra_true"], allsrc["pmdec_true"] = pm_true * np.sin(pa), pm_true * np.cos(pa)
    pmra = pm_cat * np.sin(pa) + rng.normal(0, s)
    pmdec = pm_cat * np.cos(pa) + rng.normal(0, s)
    w2sig = (0.004 * 10 ** (0.4 * (allsrc["w2"] - 12))).clip(upper=1.0)
    w1 = allsrc["w2"] + allsrc["w1w2"] + rng.normal(0, w2sig * 1.3)
    w1 = np.where(allsrc["w2"] + allsrc["w1w2"] > 19.0, np.nan, w1)  # W1 dropouts
    cw = pd.DataFrame({
        "source_name": ["J" + designation(a, b)[1:] for a, b in zip(allsrc["ra"], allsrc["dec"])],
        "source_id": [f"1600p450_b0-{i:06d}" for i in range(N)],
        "ra": allsrc["ra"], "dec": allsrc["dec"], "sigra": 0.1, "sigdec": 0.1,
        "ra_pm": allsrc["ra"], "dec_pm": allsrc["dec"],
        "w1mpro": w1, "w1sigmpro": w2sig * 1.3, "w1snr": 1.0857 / (w2sig * 1.3),
        "w2mpro": allsrc["w2"] + rng.normal(0, w2sig), "w2sigmpro": w2sig, "w2snr": 1.0857 / w2sig,
        "pmra": pmra, "pmdec": pmdec, "sigpmra": s, "sigpmdec": s,
        "meanobsmjd": 57170.0, "par_pm": np.nan, "par_stat": np.nan,
        "ab_flags": np.where(allsrc.get("flagged", False).fillna(False).astype(bool), "d0", "00"),
        "cc_flags": "0000",
        "nb": np.where(allsrc.get("blend", False).fillna(False).astype(bool), 2, 1),
        "na": 0, "ka": 0, "km": 0,
    })
    # loose pre-filter, as the archive query would apply it
    mu2 = cw["pmra"] ** 2 + cw["pmdec"] ** 2
    pre = (mu2 >= cfg["query"]["prefilter_pm_snr"] * np.sqrt((cw["pmra"] * cw["sigpmra"]) ** 2 + (cw["pmdec"] * cw["sigpmdec"]) ** 2)) \
        & (((cw["w1mpro"] - cw["w2mpro"]) >= cfg["query"]["prefilter_w1w2"]) | cw["w1mpro"].isna())

    import query_catwise as Q
    import crossmatch_gaia as G
    qf = C.query_field(field)
    tiles = C.field_tiles(qf, cfg["query"]["tile_deg"])

    def write_cache(kind, name, q, df):
        d = C.raw_dir(kind)
        df.to_parquet(d / f"{name}.parquet", index=False)
        (d / f"{name}.json").write_text(json.dumps({"query": q, "timestamp_utc": "synthetic", "rows": len(df)}))

    def tile_of(ra, dec, t):
        rin = (ra >= t["ra_min"]) & (ra < t["ra_max"]) if t["ra_min"] <= t["ra_max"] else (ra >= t["ra_min"]) | (ra < t["ra_max"])
        return rin & (dec >= t["dec_min"]) & (dec < t["dec_max"])

    cwp = cw[pre]
    for i, t in enumerate(tiles):
        sel = tile_of(cwp["ra"], cwp["dec"], t)
        write_cache("catwise", f"dev_{i:03d}", Q.build_query(cfg, qf, t), cwp[sel])

    # ---- Gaia at J2016: stars, bad-astrometry sources (static), bright L dwarfs
    dt = cfg["epochs"]["gaia_jyear"] - jy_cw
    gsel = (allsrc["kind"] != "ucd") | allsrc.get("in_gaia", False).fillna(False).astype(bool)
    gs = allsrc[gsel & (allsrc["w2"] < 16.0)]
    gra, gdec = C.propagate(gs["ra"], gs["dec"], gs["pmra_true"], gs["pmdec_true"], dt)
    is_ucd = (gs["kind"] == "ucd").to_numpy()
    g_mag = np.where(is_ucd, gs["w2"] + 6.0, gs["w2"] + 1.2)
    # UCDs: M_G = 16.5 (faint, as L dwarfs are); plx_mas = 1000 * 10**((M_G - G - 5) / 5)
    plx = np.where(is_ucd, 1000 * 10 ** ((16.5 - g_mag - 5) / 5), rng.uniform(0.2, 3, len(gs)))
    gaia = pd.DataFrame({
        "source_id": np.arange(len(gs)) + 10**15, "ra": gra, "dec": gdec, "ref_epoch": cfg["epochs"]["gaia_jyear"],
        "parallax": plx, "parallax_error": 0.3,
        "pmra": C.arcsec_to_mas(gs["pmra_true"]), "pmdec": C.arcsec_to_mas(gs["pmdec_true"]),
        "pmra_error": 0.3, "pmdec_error": 0.3,
        "phot_g_mean_mag": g_mag, "phot_bp_mean_mag": g_mag + np.where(is_ucd, 2.5, 0.8),
        "phot_rp_mean_mag": g_mag - np.where(is_ucd, 1.5, 0.6), "ruwe": 1.0,
    })
    for i, t in enumerate(tiles):
        sel = tile_of(gaia["ra"], gaia["dec"], t)
        write_cache("gaia", f"dev_{i:03d}", G.build_query(cfg, qf, t), gaia[sel])

    # ---- reference lists
    u = ucd[ucd["in_ucs"]]
    ra0, dec0 = C.propagate(u["ra"], u["dec"], u["pmra_true"] if "pmra_true" in u else 0, 0, 0)
    uu = allsrc.loc[allsrc["kind"].eq("ucd") & allsrc["in_ucs"].fillna(False).astype(bool)]
    ra2000, dec2000 = C.propagate(uu["ra"], uu["dec"], uu["pmra_true"], uu["pmdec_true"],
                                  cfg["epochs"]["ultracoolsheet_jyear"] - jy_cw)
    ucs = pd.DataFrame({"name": [f"SYN UCS {i}" for i in range(len(uu))],
                        "ra_j2000_formula": ra2000, "dec_j2000_formula": dec2000,
                        "spt_opt": uu["spt"].where(uu["cls"] == "L"), "spt_ir": uu["spt"].where(uu["cls"] != "L"),
                        "pmra_formula": C.arcsec_to_mas(uu["pmra_true"]),
                        "pmdec_formula": C.arcsec_to_mas(uu["pmdec_true"]), "W2": uu["w2"]})
    # an M dwarf that must be ignored
    ucs.loc[len(ucs)] = ["SYN M8", 160.0, 45.0, "M8", None, 100.0, 0.0, 11.0]
    d = C.raw_dir("refs")
    ucs.to_csv(d / "ultracoolsheet_v2.1.0_main.csv", index=False)
    bb = allsrc.loc[allsrc["kind"].eq("ucd") & allsrc["in_byw"].fillna(False).astype(bool)]
    byw = pd.DataFrame({"Name-CWISE": ["CWISE " + designation(a, b) for a, b in zip(bb["ra"], bb["dec"])],
                        "pmRA": C.arcsec_to_mas(bb["pmra_true"]), "pmDE": C.arcsec_to_mas(bb["pmdec_true"]),
                        "W2mag": bb["w2"], "phot-type": bb["cls"].where(bb["cls"] != "Y", "T")})
    ext = root / "data" / "external"
    ext.mkdir(parents=True, exist_ok=True)
    byw.to_csv(ext / "schneider2026_table1.csv", index=False)
    print(f"synthetic: {N} sources ({int(pre.sum())} pass pre-filter), {len(gaia)} Gaia, "
          f"{len(ucs)} UCS rows, {len(byw)} BYW rows, {int((~ucd['in_ucs'] & ~ucd['in_byw']).sum())} unlisted UCDs")


if __name__ == "__main__":
    main()
