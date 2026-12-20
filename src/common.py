"""Shared helpers: config, paths, caching, units, epochs, geometry, leakage guard.

Unit convention: every variable that carries a unit names it
(pm_arcsec_yr, pm_mas_yr, sep_arcsec, radius_deg, ...).
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

REPO = Path(__file__).resolve().parent.parent

# ---------------------------------------------------------------- paths/config


def data_dir() -> Path:
    return (REPO / os.environ.get("BM_DATA", "data")).resolve()


def out_dir(field: str) -> Path:
    base = (REPO / os.environ.get("BM_OUT", "out")).resolve()
    p = base / field
    p.mkdir(parents=True, exist_ok=True)
    return p


def raw_dir(*parts: str) -> Path:
    p = data_dir().joinpath("raw", *parts)
    p.mkdir(parents=True, exist_ok=True)
    return p


def derived_dir(field: str) -> Path:
    p = data_dir() / "derived" / field
    p.mkdir(parents=True, exist_ok=True)
    return p


def load_pipeline_config() -> dict:
    path = REPO / os.environ.get("BM_PIPELINE", "config/pipeline.yaml")
    with open(path) as f:
        return yaml.safe_load(f)


def load_fields() -> dict:
    path = REPO / os.environ.get("BM_FIELDS", "config/fields.yaml")
    with open(path) as f:
        return yaml.safe_load(f)


def get_field(name: str) -> dict:
    fields = load_fields()["fields"]
    if name not in fields:
        sys.exit(f"Unknown field {name!r}; known: {sorted(fields)}")
    f = dict(fields[name])
    f["name"] = name
    return f


def field_arg_parser(desc: str) -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description=desc)
    ap.add_argument("--field", default="dev", help="field name from config/fields.yaml")
    return ap


# ---------------------------------------------------------------- leakage guard

FREEZE_MARKER = "STATUS: FROZEN"
FROZEN_FILES = ["config/pipeline.yaml", "config/fields.yaml"]


def frozen_files() -> list[str]:
    """FROZEN_FILES plus the active fields file (BM_FIELDS), when it is another file (v5)."""
    active = os.environ.get("BM_FIELDS", "config/fields.yaml")
    return FROZEN_FILES + ([active] if active not in FROZEN_FILES else [])


def file_sha256(rel: str) -> str:
    return hashlib.sha256((REPO / rel).read_bytes()).hexdigest()


def _git(*args) -> subprocess.CompletedProcess:
    return subprocess.run(["git", *args], cwd=REPO, capture_output=True, text=True)


def prereg_is_frozen() -> tuple[bool, str]:
    """Frozen means all of:
    * prereg/thresholds.md has the line 'STATUS: FROZEN' on its own;
    * it records '<file> sha256: <hex>' for each of FROZEN_FILES, matching the files now;
    * config/, src/ and prereg/ have no uncommitted changes and thresholds.md is tracked.
    """
    path = REPO / "prereg" / "thresholds.md"
    if not path.exists():
        return False, "prereg/thresholds.md does not exist"
    text = path.read_text()
    if not re.search(rf"^{re.escape(FREEZE_MARKER)}\s*$", text, flags=re.M):
        return False, f"prereg/thresholds.md lacks a line reading exactly '{FREEZE_MARKER}'"
    for rel in frozen_files():
        m = re.search(rf"^{re.escape(rel)} sha256: ([0-9a-f]{{64}})\s*$", text, flags=re.M)
        if not m:
            return False, f"prereg/thresholds.md does not record '{rel} sha256: <hash>'"
        if m.group(1) != file_sha256(rel):
            return False, f"{rel} has changed since the freeze (sha256 differs)"
    try:
        tracked = _git("ls-files", "--error-unmatch", str(path)).returncode == 0
        dirty = _git("diff", "--quiet", "HEAD", "--", "config", "src", "prereg").returncode != 0
    except FileNotFoundError:
        return False, "git not available to verify the freeze"
    if not tracked or dirty:
        return False, "prereg/thresholds.md is not committed, or config/, src/ or prereg/ have uncommitted changes"
    return True, "frozen"


def committed_test_fields() -> list[dict]:
    """role: test fields from the committed config/fields.yaml (and the active fields file)."""
    out = []
    try:
        r = _git("show", "HEAD:config/fields.yaml")
        if r.returncode == 0:
            out += [f for f in (yaml.safe_load(r.stdout) or {}).get("fields", {}).values() if f.get("role") == "test"]
    except FileNotFoundError:
        pass
    out += [f for f in load_fields().get("fields", {}).values() if f.get("role") == "test"]
    return out


def guard_test_field(field: dict) -> None:
    """Refuse to touch test-field sky (archive data, reference lists, results) before the freeze.

    A field counts as test sky if it is marked role: test OR overlaps any role: test
    field in the committed config/fields.yaml or the active fields file, whatever
    name or role it is given now.
    """
    overlaps = [t for t in committed_test_fields()
                if angsep_deg(field["ra_deg"], field["dec_deg"], t["ra_deg"], t["dec_deg"])
                < field["radius_deg"] + t["radius_deg"]]
    if field.get("role") != "test" and not overlaps:
        return
    ok, why = prereg_is_frozen()
    if not ok:
        sys.exit(f"Refusing to run field {field.get('name')!r} (test sky): {why}. "
                 "Freeze thresholds first (CLAUDE.md: rules that protect the result).")


def git_hash() -> str:
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO,
                              capture_output=True, text=True).stdout.strip() or "unknown"
    except FileNotFoundError:
        return "unknown"


# ---------------------------------------------------------------- query cache


def cache_key(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()[:16]


def cached_query(kind: str, query_text: str, runner, *, name: str | None = None) -> pd.DataFrame:
    """Return the cached result for query_text, or run runner() once and cache it.

    Cache layout: data/raw/<kind>/<name or hash>.parquet plus .json holding the
    exact query text, a UTC timestamp and the row count. Never re-queries when a
    cache file exists (CLAUDE.md).
    """
    d = raw_dir(kind)
    stem = name or cache_key(query_text)
    pq, meta = d / f"{stem}.parquet", d / f"{stem}.json"
    if pq.exists() and meta.exists():
        stored = json.loads(meta.read_text())
        if stored.get("query") != query_text:
            raise RuntimeError(f"Cache {pq} was made by a different query. Delete it to re-query.")
        return pd.read_parquet(pq)
    if os.environ.get("BM_OFFLINE") == "1":
        raise RuntimeError(f"Offline and no cache for {kind}/{stem}")
    df = runner()
    df.to_parquet(pq, index=False)
    meta.write_text(json.dumps({
        "query": query_text,
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "rows": int(len(df)),
    }, indent=2))
    return df


def tap_query(url: str, adql: str, *, sync_ok: bool = True, maxrec: int = 2_000_000) -> pd.DataFrame:
    """Run ADQL on a TAP service. sync_ok=False forces async (the Gaia archive caps
    anonymous synchronous results at a few thousand rows)."""
    import pyvo

    svc = pyvo.dal.TAPService(url)
    if sync_ok:
        try:
            res = svc.run_sync(adql, maxrec=maxrec)
        except Exception:
            res = svc.run_async(adql, maxrec=maxrec)
    else:
        res = svc.run_async(adql, maxrec=maxrec)
    # a truncated result must never be cached as if complete
    if str(getattr(res, "query_status", "")).upper() == "OVERFLOW":
        raise RuntimeError(f"TAP result truncated (OVERFLOW) for: {adql[:200]}... Use smaller tiles.")
    df = tidy_tap_frame(res.to_table().to_pandas())
    check_row_cap(df, maxrec, adql)
    return df


# Row counts at which TAP services are known to cut results without an OVERFLOW status
# (found 2026-12-15 in the MW-satellite hunt: ESA Gaia sync 50,000; GAVO default MAXREC 20,000;
# ESA anonymous sync 2,000 on older endpoints).
SILENT_ROW_CAPS = (2_000, 20_000, 50_000, 100_000, 3_000_000)


def check_row_cap(df: pd.DataFrame, maxrec: int, adql: str = "") -> None:
    """Raise if a result is at maxrec or exactly at a known silent server cap: treat it as truncated."""
    n = len(df)
    if n >= maxrec or n in SILENT_ROW_CAPS:
        raise RuntimeError(f"TAP result has {n} rows, a row cap: probably truncated, not cached. "
                           f"Use smaller tiles. Query: {adql[:200]}...")


def tidy_tap_frame(df: pd.DataFrame) -> pd.DataFrame:
    df.columns = [c.lower() for c in df.columns]
    for c in df.columns:  # bytes -> str wherever any element is bytes
        if df[c].dtype == object and df[c].map(lambda v: isinstance(v, bytes)).any():
            df[c] = df[c].map(lambda v: v.decode("utf-8") if isinstance(v, bytes) else v)
    return df


# ---------------------------------------------------------------- units

MAS_PER_ARCSEC = 1000.0
ARCSEC_PER_DEG = 3600.0


def mas_to_arcsec(x_mas):
    return np.asarray(x_mas, dtype=float) / MAS_PER_ARCSEC


def arcsec_to_mas(x_arcsec):
    return np.asarray(x_arcsec, dtype=float) * MAS_PER_ARCSEC


def total_pm(pmra, pmdec):
    """Total proper motion, same unit as inputs. pmra must already include cos(dec)."""
    return np.hypot(np.asarray(pmra, float), np.asarray(pmdec, float))


def total_pm_error(pmra, pmdec, sig_pmra, sig_pmdec):
    """1-sigma error on total motion by linear propagation; same unit as inputs."""
    pmra, pmdec = np.asarray(pmra, float), np.asarray(pmdec, float)
    mu = np.hypot(pmra, pmdec)
    with np.errstate(invalid="ignore", divide="ignore"):
        err = np.sqrt((pmra * sig_pmra) ** 2 + (pmdec * sig_pmdec) ** 2) / mu
    return np.where(mu > 0, err, np.hypot(sig_pmra, sig_pmdec) / np.sqrt(2))


def reduced_pm_w2(w2_mag, pm_arcsec_yr):
    """H_W2 = W2 + 5 log10(mu) + 5 with mu in arcsec/yr (SPEC step 5)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.asarray(w2_mag, float) + 5 * np.log10(np.asarray(pm_arcsec_yr, float)) + 5


def abs_mag_from_parallax(mag, plx_mas):
    """M = m + 5 log10(plx_arcsec) + 5."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.asarray(mag, float) + 5 * np.log10(mas_to_arcsec(plx_mas)) + 5


# ---------------------------------------------------------------- epochs


def mjd_to_jyear(mjd):
    """Julian epoch: J = 2000.0 + (MJD - 51544.5) / 365.25."""
    return 2000.0 + (np.asarray(mjd, float) - 51544.5) / 365.25


def propagate(ra_deg, dec_deg, pmra_arcsec_yr, pmdec_arcsec_yr, dt_yr):
    """Move positions by proper motion over dt_yr (linear, tangent plane on the sphere).

    pmra_arcsec_yr is mu_alpha* = mu_alpha cos(dec) (CatWISE and Gaia both use this).
    Missing motions are treated as zero.
    """
    ra = np.radians(np.asarray(ra_deg, float))
    dec = np.radians(np.asarray(dec_deg, float))
    pmra = np.nan_to_num(np.asarray(pmra_arcsec_yr, float))
    pmdec = np.nan_to_num(np.asarray(pmdec_arcsec_yr, float))
    dt_yr = np.asarray(dt_yr, float)
    # offsets in radians on the tangent plane, then exact gnomonic de-projection
    xi = np.radians(pmra * dt_yr / ARCSEC_PER_DEG)
    eta = np.radians(pmdec * dt_yr / ARCSEC_PER_DEG)
    denom = np.cos(dec) - eta * np.sin(dec)
    ra_new = ra + np.arctan2(xi, denom)
    dec_new = np.arctan2(np.sin(dec) + eta * np.cos(dec), np.hypot(xi, denom))
    return np.degrees(ra_new) % 360.0, np.degrees(dec_new)


# ---------------------------------------------------------------- geometry


def angsep_deg(ra1, dec1, ra2, dec2):
    """Great-circle separation (Vincenty), degrees."""
    ra1, dec1, ra2, dec2 = map(lambda x: np.radians(np.asarray(x, float)), (ra1, dec1, ra2, dec2))
    dra = ra2 - ra1
    num = np.hypot(np.cos(dec2) * np.sin(dra),
                   np.cos(dec1) * np.sin(dec2) - np.sin(dec1) * np.cos(dec2) * np.cos(dra))
    den = np.sin(dec1) * np.sin(dec2) + np.cos(dec1) * np.cos(dec2) * np.cos(dra)
    return np.degrees(np.arctan2(num, den))


def cap_area_deg2(radius_deg: float) -> float:
    """Area of a spherical cap, deg^2."""
    sr = 2 * np.pi * (1 - np.cos(np.radians(radius_deg)))
    return float(sr * (180 / np.pi) ** 2)


QUERY_PAD_DEG = 0.02  # queries cover a slightly larger circle; membership is then decided on ra_pm/dec_pm


def query_field(field: dict) -> dict:
    """The circle archives are queried over: the field plus a small pad, so sources
    near the edge are not lost to the difference between query and membership positions."""
    return dict(field, radius_deg=field["radius_deg"] + QUERY_PAD_DEG)


def in_field(ra_deg, dec_deg, field: dict):
    return angsep_deg(ra_deg, dec_deg, field["ra_deg"], field["dec_deg"]) <= field["radius_deg"]


def field_tiles(field: dict, tile_deg: float) -> list[dict]:
    """Split a circular field into Dec bands x RA boxes overlapping the circle.

    Each tile is a (ra_min, ra_max, dec_min, dec_max) box; the query also applies
    the field circle, so tiles partition the field without overlap. RA boxes may
    wrap through 0 (ra_min > ra_max).
    """
    r, ra0, dec0 = field["radius_deg"], field["ra_deg"], field["dec_deg"]
    dec_lo, dec_hi = max(-90.0, dec0 - r), min(90.0, dec0 + r)
    tiles = []
    edges = np.arange(dec_lo, dec_hi, tile_deg)
    for dlo in edges:
        dhi = min(dlo + tile_deg, dec_hi)
        maxabs = min(89.9, max(abs(dlo), abs(dhi)))
        half_width = r / np.cos(np.radians(maxabs)) if abs(dec0) + r < 89.9 else 180.0
        half_width = min(half_width + tile_deg, 180.0)
        width = 2 * half_width
        n = max(1, int(np.ceil(width * np.cos(np.radians(maxabs)) / tile_deg)))
        step = width / n
        for i in range(n):
            lo = (ra0 - half_width + i * step) % 360
            hi = (ra0 - half_width + (i + 1) * step) % 360
            tiles.append({"ra_min": round(lo, 6), "ra_max": round(hi, 6),
                          "dec_min": round(float(dlo), 6), "dec_max": round(float(dhi), 6)})
    return tiles


def ra_box_condition(col_ra: str, col_dec: str, t: dict) -> str:
    if t["ra_min"] <= t["ra_max"]:
        ra_cond = f"{col_ra} >= {t['ra_min']} AND {col_ra} < {t['ra_max']}"
    else:
        ra_cond = f"({col_ra} >= {t['ra_min']} OR {col_ra} < {t['ra_max']})"
    return f"{ra_cond} AND {col_dec} >= {t['dec_min']} AND {col_dec} < {t['dec_max']}"


def nearest_match(ra1, dec1, ra2, dec2, radius_arcsec: float):
    """For each source in set 1, index of the nearest source in set 2 within radius.

    Returns (idx, sep_arcsec) with idx = -1 and sep = nan where no match.
    Uses astropy's KD-tree matcher.
    """
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    n1 = len(ra1)
    idx = np.full(n1, -1, dtype=int)
    sep = np.full(n1, np.nan)
    if n1 == 0 or len(ra2) == 0:
        return idx, sep
    c1 = SkyCoord(np.asarray(ra1, float) * u.deg, np.asarray(dec1, float) * u.deg)
    c2 = SkyCoord(np.asarray(ra2, float) * u.deg, np.asarray(dec2, float) * u.deg)
    j, s, _ = c1.match_to_catalog_sky(c2)
    s_arcsec = s.to(u.arcsec).value
    ok = s_arcsec <= radius_arcsec
    idx[ok] = j[ok]
    sep[ok] = s_arcsec[ok]
    return idx, sep


def write_csv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False, float_format="%.6g")
    print(f"wrote {path.relative_to(REPO) if path.is_relative_to(REPO) else path} ({len(df)} rows)")
