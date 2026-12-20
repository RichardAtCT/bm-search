"""Known-stream tracks as point sets (ra, dec, dm) and segment matching."""
import numpy as np, pandas as pd, healpy as hp
C = "/tmp/streams/config/"

def gc_points(ra1, dec1, ra2, dec2, step=0.2):
    a = hp.ang2vec(ra1, dec1, lonlat=True); b = hp.ang2vec(ra2, dec2, lonlat=True)
    om = np.arccos(np.clip(np.dot(a, b), -1, 1)); n = max(2, int(np.degrees(om)/step) + 1)
    t = np.linspace(0, 1, n)
    v = (np.sin((1-t)*om)[:, None]*a + np.sin(t*om)[:, None]*b) / np.sin(om)
    return hp.vec2ang(v, lonlat=True)

def known_tracks():
    out = []
    g = pd.read_csv(C + "galstreams_track_points.csv")
    for name, d in g.groupby("name"):
        dm = 5*np.log10(np.clip(d.d_kpc.values, 0.1, None)*100)
        out.append(dict(name=name, src="galstreams", ra=d.ra.values, dec=d.dec.values, dm=dm))
    for f, src in [("wayfinding_table1.csv", "Wayfinding2026"), ("euclid_dr1_streams.csv", "EuclidDR1")]:
        for _, r in pd.read_csv(C + f).iterrows():
            ra, dec = gc_points(r.ra1, r.dec1, r.ra2, r.dec2)
            out.append(dict(name=r["name"], src=src, ra=ra, dec=dec, dm=np.full(len(ra), r.dm)))
    s = pd.read_csv("/tmp/streams/ext/serp24/orbit_model.csv"); s = s[(s.ra > 205) & (s.ra < 247)]
    out.append(dict(name="Serpens-24", src="Skydex", ra=s.ra.values, dec=s.dec.values, dm=s.dm.values))
    c = pd.read_csv(C + "corbor_orbit_track.csv"); c = c[(c.ra > 229) & (c.ra < 248.5)]
    out.append(dict(name="CorBor-Serpens", src="Skydex", ra=c.ra.values, dec=c.dec.values, dm=c.dm.values))
    for t in out: t["vec"] = hp.ang2vec(t["ra"], t["dec"], lonlat=True)
    return out

def match_segment(ra1, dec1, ra2, dec2, dm, tracks, tol_deg=1.0, dm_tol=None, min_frac=0.5):
    """Return list of (name, src, frac) for tracks that cover >= min_frac of the segment within tol."""
    ra, dec = gc_points(ra1, dec1, ra2, dec2, 0.5); v = hp.ang2vec(ra, dec, lonlat=True)
    res = []
    for t in tracks:
        cosd = v @ t["vec"].T
        j = np.argmax(cosd, axis=1); sep = np.degrees(np.arccos(np.clip(cosd[np.arange(len(v)), j], -1, 1)))
        close = sep < tol_deg
        if dm_tol is not None and np.isfinite(dm):
            close &= np.abs(t["dm"][j] - dm) <= dm_tol
        f = close.mean()
        if f >= min_frac: res.append((t["name"], t["src"], round(float(f), 2)))
    return res
