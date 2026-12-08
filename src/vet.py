"""Step 7: check unknown survivors against SIMBAD, fetch unWISE cutouts, write notes.

For each survivor labelled 'unknown' by truth.py:
  * SIMBAD TAP cone (cached). SIMBAD positions are J2000, so the radius grows by
    16 yr of the source's CatWISE motion.
  * unWISE coadd cutouts (W1, W2) for several releases (allwise ... neoN), as one PNG
    strip per candidate, cached in data/raw/unwise/. These coadds are cumulative, so
    they show artefacts, blends and bright neighbours well but motion only weakly;
    for motion, check the time-resolved epochs in WiseView (link in the notes).
  * an automatic label and a short note. Labels are proposals; Richard checks by eye
    and fills `eye_label` in out/<field>/vet_notes.csv.

Automatic labels:
  bad astrometry   close (<1") Gaia match, not much brighter, whose motion disagrees with CatWISE
  ordinary star    nearest SIMBAD object has a spectral type earlier than M5
  known in SIMBAD  SIMBAD calls it a brown dwarf / L/T/Y / >=M7 but it isn't in our lists
  check            something ambiguous (a high-motion star with no type, a wide Gaia
                   neighbour with a different motion, a non-stellar SIMBAD type)
  lead             nothing found: an unlisted candidate (a lead, not a discovery)
Only 'bad astrometry' and 'ordinary star' (plus eye labels 'image artefact' and
'blend') count as false positives.

Run with --offline to skip the network (labels then rest on Gaia only).
"""
from __future__ import annotations

import io
import os
import re
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd

import common as C

UCD_OTYPES = {"BD*", "BD?", "BrownD*", "BrownD?"}
FP_LABELS = {"bad astrometry", "ordinary star", "image artefact", "blend"}


def simbad_lookup(row, cfg) -> pd.DataFrame:
    mu = float(np.nan_to_num(row["pm_arcsec_yr"]))
    # back-propagate the CatWISE position to J2000 then search with a margin
    jy = float(C.mjd_to_jyear(cfg["epochs"]["catwise_mjd"]))
    ra0, dec0 = C.propagate(row["ra_deg"], row["dec_deg"], row["pmra_arcsec_yr"], row["pmdec_arcsec_yr"], 2000.0 - jy)
    rad_deg = (cfg["vet"]["simbad_radius_arcsec"] + 0.2 * mu * (jy - 2000.0)) / 3600
    q = ("SELECT main_id, ra, dec, otype, sp_type, pmra, pmdec FROM basic WHERE "
         f"CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {float(ra0):.6f}, {float(dec0):.6f}, {rad_deg:.6f})) = 1")
    df = C.cached_query("simbad", q, lambda: C.tap_query(cfg["archives"]["simbad_tap"], q))
    if len(df):  # nearest first (SIMBAD order is arbitrary)
        df = df.assign(sep_arcsec=C.angsep_deg(df["ra"], df["dec"], float(ra0), float(dec0)) * 3600)
        df = df.sort_values("sep_arcsec").reset_index(drop=True)
    return df


def is_ucd(otype: str, sptype: str) -> bool:
    if str(otype).strip() in UCD_OTYPES:
        return True
    s = str(sptype).strip()
    if re.match(r"^(sd|esd|d/sd)?[LTY]\d", s):
        return True
    m = re.match(r"^M(\d+(?:\.\d+)?)", s)
    return bool(m and float(m.group(1)) >= 7)


def fetch_cutouts(row, cfg) -> dict:
    """Return {version: {band: 2-D array}}; cached tarballs in data/raw/unwise/<source>/."""
    from astropy.io import fits
    import requests

    out = {}
    d = C.raw_dir("unwise", re.sub(r"[^A-Za-z0-9._+-]", "_", str(row["source_id"])))
    for ver in cfg["vet"]["unwise_versions"]:
        tgz = d / f"{ver}.tar.gz"
        if not tgz.exists():
            params = {"version": ver, "ra": f"{row['ra_deg']:.6f}", "dec": f"{row['dec_deg']:.6f}",
                      "size": cfg["vet"]["cutout_size_pix"], "bands": "12", "file_img_m": "on"}
            r = requests.get(cfg["archives"]["unwise_cutout"], params=params, timeout=120)
            r.raise_for_status()
            tgz.write_bytes(r.content)
            (d / f"{ver}.json").write_text(f'{{"query": "{r.url}"}}')
        bands = {}
        with tarfile.open(tgz) as tf:  # read in memory, never extract to disk
            for m in tf.getmembers():
                if not m.isfile() or not m.name.endswith(".fits"):
                    continue
                band = "w1" if "-w1-" in m.name else ("w2" if "-w2-" in m.name else None)
                if band and band not in bands:  # first tile covering the position
                    with fits.open(io.BytesIO(tf.extractfile(m).read())) as h:
                        bands[band] = np.asarray(h[0].data, float)
        out[ver] = bands
    return out


def cutout_png(row, cut: dict, path: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    vers = list(cut)
    fig, axes = plt.subplots(2, len(vers), figsize=(2.2 * len(vers), 4.6), squeeze=False)
    for j, v in enumerate(vers):
        for i, b in enumerate(("w1", "w2")):
            ax = axes[i, j]
            img = cut[v].get(b)
            if img is not None:
                lo, hi = np.nanpercentile(img, [5, 99.5])
                ax.imshow(img, origin="lower", cmap="gray_r", vmin=lo, vmax=hi)
                cy, cx = (np.array(img.shape) - 1) / 2
                ax.plot([cx], [cy], marker="+", color="tab:red", ms=14, mew=0.8)
            ax.set_xticks([]); ax.set_yticks([])
            ax.set_title(f"{v} {b.upper()}", fontsize=8)
    fig.suptitle(f"{row['source_name']}  mu={row['pm_arcsec_yr']:.2f}\"/yr  W1-W2={row['w1w2']:.2f}", fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def early_type(sptype) -> bool:
    """True for a spectral type clearly earlier than M5 (O-K, or M0-M4.5)."""
    s = str(sptype or "").strip()
    if re.match(r"^[OBAFGK]", s):
        return True
    m = re.match(r"^M(\d+(?:\.\d+)?)", s)
    return bool(m and float(m.group(1)) < 5)


def wiseview_link(row) -> str:
    return (f"http://byw.tools/wiseview#ra={row['ra_deg']:.5f}&dec={row['dec_deg']:.5f}"
            "&size=176&band=3&speed=164&minbright=-50&maxbright=500&window=0.5&diff_by_window=false")


def auto_label(row, simbad: pd.DataFrame | None) -> tuple[str, str]:
    notes = []
    if bool(row.get("gaia_match")) and bool(row.get("gaia_pm_mismatch")):
        desc = (f"Gaia {row['gaia_source_id']} at {row['gaia_sep_arcsec']:.2f}\" has motion "
                f"{row['gaia_pm_total_arcsec_yr']:.3f}\"/yr vs CatWISE {row['pm_arcsec_yr']:.3f}\"/yr")
        # a distant or much brighter Gaia source may just be a neighbour of a real mover
        much_brighter = np.isfinite(row.get("gaia_g", np.nan)) and row["gaia_g"] < row["w2mpro"] - 1.0
        if row["gaia_sep_arcsec"] <= 1.0 and not much_brighter:
            return "bad astrometry", desc
        notes.append(desc + " (possibly an unrelated neighbour)")
        return "check", "; ".join(notes + [wiseview_link(row)])
    if simbad is not None and len(simbad):
        s = simbad.iloc[0]
        desc = f"SIMBAD {s['main_id']} ({s['otype']}, SpT {s['sp_type'] or '-'})"
        if any(is_ucd(r["otype"], r["sp_type"]) for _, r in simbad.iterrows()):
            return "known in SIMBAD", desc + "; ultracool in SIMBAD but not in the reference lists"
        if early_type(s["sp_type"]):
            return "ordinary star", desc
        otype = str(s["otype"]).strip()
        if otype in {"PM*", "HPM*", "LM*", "low-mass*", "**"} or otype.endswith("*"):
            return "check", desc + " (star with no or late SpT in SIMBAD; may still be ultracool); " + wiseview_link(row)
        notes.append(desc + " (non-stellar type, check)")
    if bool(row.get("gaia_match")):
        notes.append(f"Gaia match G={row['gaia_g']:.2f}, plx={row['gaia_plx_mas']:.2f} mas")
    else:
        notes.append("no Gaia DR3 counterpart")
    notes.append(f"W2={row['w2mpro']:.2f}, W1-W2={row['w1w2']:.2f}, mu={row['pm_arcsec_yr']:.3f}+/-"
                 f"{row['sig_pm_arcsec_yr']:.3f}\"/yr, H_W2={row['h_w2']:.2f}")
    notes.append(wiseview_link(row))
    return "lead", "; ".join(notes)


def main() -> None:
    ap = C.field_arg_parser(__doc__.splitlines()[0])
    ap.add_argument("--offline", action="store_true", help="skip SIMBAD and cutouts")
    ap.add_argument("--max-cutouts", type=int, default=200)
    args = ap.parse_args()
    if args.offline:
        os.environ["BM_OFFLINE"] = "1"
    cfg = C.load_pipeline_config()
    field = C.get_field(args.field)
    C.guard_test_field(field)
    d = C.derived_dir(field["name"])
    o = C.out_dir(field["name"])
    surv = pd.read_parquet(d / "survivors_labelled.parquet")
    unk = surv[surv["label"] == "unknown"].copy()
    rows = []
    cut_dir = o / "cutouts"
    for n, (_, r) in enumerate(unk.iterrows()):
        simbad, simbad_note = None, "not checked (offline)"
        if not args.offline:
            try:
                simbad = simbad_lookup(r, cfg)
                simbad_note = f"{len(simbad)} SIMBAD objects in cone"
            except Exception as e:
                simbad_note = f"SIMBAD query failed: {e}"
        label, note = auto_label(r, simbad)
        png = ""
        if not args.offline and n < args.max_cutouts:
            try:
                cut_dir.mkdir(exist_ok=True)
                p = cut_dir / f"{r['rank']:04d}_{re.sub(r'[^A-Za-z0-9+.-]', '_', r['source_name'])}.png"
                cutout_png(r, fetch_cutouts(r, cfg), p)
                png = str(p.relative_to(o))
            except Exception as e:
                note += f"; cutouts failed: {e}"
        rows.append({"rank": r["rank"], "source_name": r["source_name"], "source_id": r["source_id"],
                     "ra_deg": r["ra_deg"], "dec_deg": r["dec_deg"], "w2mpro": r["w2mpro"], "w1w2": r["w1w2"],
                     "pm_arcsec_yr": r["pm_arcsec_yr"], "h_w2": r["h_w2"], "auto_label": label,
                     "simbad": simbad_note, "note": note, "cutout_png": png, "eye_label": "", "eye_note": ""})
    notes = pd.DataFrame(rows, columns=["rank", "source_name", "source_id", "ra_deg", "dec_deg", "w2mpro", "w1w2",
                                        "pm_arcsec_yr", "h_w2", "auto_label", "simbad", "note", "cutout_png",
                                        "eye_label", "eye_note"])
    # keep any eye labels Richard already entered
    prev = o / "vet_notes.csv"
    if prev.exists():
        old = pd.read_csv(prev, dtype=str).set_index("source_id")
        for c in ("eye_label", "eye_note"):
            notes[c] = notes["source_id"].map(old[c]).fillna("") if c in old else ""
    C.write_csv(notes, prev)
    print(notes["auto_label"].value_counts().to_string() if len(notes) else "no unknown survivors")


if __name__ == "__main__":
    main()
