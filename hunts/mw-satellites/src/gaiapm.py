"""Gaia DR4 proper-motion coherence test for a matched-filter peak.
Isochrone-selected LS DR11 stars (g < gmax) are matched to Gaia DR4 (1"). Stars inside r_in
and with parallax consistent with the peak distance are compared with the same selection in an
annulus (field). Statistic: the maximum, over a grid of PM centres, of the Poisson significance
of the inner count within a PM circle vs the field expectation scaled by area."""
import os, io, json, time, requests, numpy as np, pandas as pd
from scipy import stats
from mfilter import tangent
MAXREC = 400000   # GAVO default MAXREC is 20,000 rows and truncates silently
TAP = "https://dc.g-vo.org/tap/sync"  # GAVO gaia.dr4lite mirror (ESA archive was slow on 2026-12-15)
CACHE = os.environ.get("MWS_GAIA", "/tmp/mws/data/raw/gaia")
os.makedirs(CACHE, exist_ok=True)

def gaia_cone(ra, dec, rad_deg, gmax=21.0, dm=None):
    extra = ""
    if dm is not None:
        D = 10**((dm - 10)/5); rp = reflex_pm(ra, dec, D); R = 400/(4.74*D)
        extra = (f" AND ruwe < 1.4 AND parallax - {1/D:.5f} < 3*parallax_error"
                 f" AND SQRT(POWER(pmra-({rp[0]:.3f}),2)+POWER(pmdec-({rp[1]:.3f}),2)) < {R:.3f} + 3*SQRT(POWER(pmra_error,2)+POWER(pmdec_error,2))")
    key = f"{CACHE}/dr4_{ra:.4f}_{dec:+.4f}_{rad_deg:.3f}" + (f"_dm{dm:.2f}" if dm is not None else "") + ".parquet"
    if os.path.exists(key): return pd.read_parquet(key)
    q = f"""SELECT source_id, ra, dec, pmra, pmdec, pmra_error, pmdec_error, parallax, parallax_error,
    phot_g_mean_mag, phot_bp_mean_mag - phot_rp_mean_mag AS bp_rp, ruwe FROM gaia.dr4lite
    WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{rad_deg})) AND pmra IS NOT NULL AND phot_g_mean_mag < {gmax}""" + extra
    def run(qq, tries):
        for i in range(tries):
            try:
                r = requests.post(TAP, data=dict(QUERY=qq, LANG="ADQL", REQUEST="doQuery", FORMAT="csv", MAXREC=MAXREC), timeout=(15, 150))
                if r.status_code == 200 and not r.text.startswith("<"):
                    x = pd.read_csv(io.StringIO(r.text))
                    if len(x) >= MAXREC: return None   # truncated: treat as failure so the cone is tiled
                    return x
            except requests.RequestException: pass
            time.sleep(5 + 5*i)
        return None
    d = run(q, 1); qs = [q]
    if d is None:   # dense field: the mirror's sync limit (~20 s) is exceeded; tile the disc with 7 circles of half radius, recursively
        base = q.split("WHERE 1=CONTAINS")[0]; rest = q.split(f"CIRCLE('ICRS',{ra},{dec},{rad_deg}))", 1)[1]
        qs = []
        def tile(ra0, dec0, r0, depth):
            qq = base + f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra0:.6f},{dec0:.6f},{r0:.6f}))" + rest
            x = run(qq, 2) if depth > 0 else None
            if x is not None: qs.append(qq); return [x]
            if depth >= 3: raise RuntimeError("gaia query failed")
            out = []; rc = r0/2; dd = r0*np.sqrt(3)/2
            for k in range(7):
                if k == 0: a, b = ra0, dec0
                else:
                    th = np.radians(60*k); b = dec0 + dd*np.sin(th); a = ra0 + dd*np.cos(th)/np.cos(np.radians(b))
                out += tile(a, b, rc, depth + 1)
            return out
        parts = pd.concat(tile(ra, dec, rad_deg, 0), ignore_index=True).drop_duplicates("source_id")
        from astropy.coordinates import SkyCoord; import astropy.units as u
        sep = SkyCoord(parts.ra.values*u.deg, parts.dec.values*u.deg).separation(SkyCoord(ra*u.deg, dec*u.deg)).deg
        d = parts[sep < rad_deg].reset_index(drop=True)
    if d is None: raise RuntimeError("gaia query failed")
    d.to_parquet(key)
    json.dump(dict(query=qs if len(qs) > 1 else q, utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())), open(key + ".json", "w"))
    return d

def match(ls, ga, tol_arcsec=1.0):
    from scipy.spatial import cKDTree
    ra0, dec0 = ga.ra.mean(), ga.dec.mean()
    xl, yl = tangent(ls.ra.values, ls.dec.values, ra0, dec0); xg, yg = tangent(ga.ra.values, ga.dec.values, ra0, dec0)
    t = cKDTree(np.c_[xg, yg]); dd, ii = t.query(np.c_[xl, yl], distance_upper_bound=tol_arcsec/3600)
    ok = np.isfinite(dd)
    m = ls[ok].copy().reset_index(drop=True)
    for c in ["pmra", "pmdec", "pmra_error", "pmdec_error", "parallax", "parallax_error", "phot_g_mean_mag", "ruwe", "source_id"]:
        m[c] = ga[c].values[ii[ok]]
    return m

def pm_test(stars, ra, dec, dm, r_in_deg, r_out1=0.25, r_out2=0.75, rho=1.0, plx_sys=0.03):
    """stars: isochrone-selected LS stars matched to Gaia (cols ra, dec, pmra, pmdec, errors, parallax).
    Returns dict with best PM centre, counts, significance."""
    d_kpc = 10**((dm - 10)/5)
    s = stars[(stars.ruwe < 1.4) & (stars.parallax - 3*np.hypot(stars.parallax_error, plx_sys) < 1/d_kpc)
              & (np.hypot(stars.pmra, stars.pmdec) < 10)]
    x, y = tangent(s.ra.values, s.dec.values, ra, dec); r = np.hypot(x, y)
    inn = s[r < r_in_deg]; fld = s[(r > r_out1) & (r < r_out2)]
    area_ratio = r_in_deg**2 / (r_out2**2 - r_out1**2)
    best = dict(sig=0.0, n=0, lam=0.0, pmra=np.nan, pmdec=np.nan, n_in=len(inn), n_field=len(fld))
    if len(inn) < 2: return best
    grid = np.arange(-6, 6.01, 0.25)
    for a in grid:
        for b in grid:
            ri = np.hypot(inn.pmra - a, inn.pmdec - b); rf = np.hypot(fld.pmra - a, fld.pmdec - b)
            # inflate circle by each star's own error
            n = int(np.sum(ri < np.hypot(rho, 2*np.hypot(inn.pmra_error, inn.pmdec_error)/np.sqrt(2))))
            lam = np.sum(rf < np.hypot(rho, 2*np.hypot(fld.pmra_error, fld.pmdec_error)/np.sqrt(2))) * area_ratio + 0.05
            if n >= 2:
                sg = stats.norm.isf(max(stats.poisson.sf(n - 1, lam), 1e-300))
                if sg > best["sig"]: best.update(sig=float(sg), n=n, lam=float(lam), pmra=a, pmdec=b)
    return best

# ---------- comparison-aperture test (Wechsler 2026-style, with DR11 isochrone selection) ----------
def reflex_pm(ra, dec, d_kpc):
    """Solar reflex proper motion (mas/yr) of a stationary object at (ra,dec,d) in the Galactocentric frame."""
    import astropy.units as u
    from astropy.coordinates import SkyCoord, Galactocentric, ICRS, CartesianDifferential
    c = SkyCoord(ra=ra*u.deg, dec=dec*u.deg, distance=d_kpc*u.kpc)
    g = c.transform_to(Galactocentric())
    gs = SkyCoord(x=g.x, y=g.y, z=g.z, v_x=0*u.km/u.s, v_y=0*u.km/u.s, v_z=0*u.km/u.s, frame=Galactocentric())
    i = gs.transform_to(ICRS())
    return float(i.pm_ra_cosdec.to_value(u.mas/u.yr)), float(i.pm_dec.to_value(u.mas/u.yr))

def group_size(pmra, pmdec, era, edec, s_masyr):
    """Largest number of sources whose PMs agree (chi2<4.61) with one of them (that one included)."""
    n = len(pmra)
    if n == 0: return 0
    dx = pmra[:, None] - pmra[None, :]; dy = pmdec[:, None] - pmdec[None, :]
    vx = era[:, None]**2 + era[None, :]**2 + 2*s_masyr**2; vy = edec[:, None]**2 + edec[None, :]**2 + 2*s_masyr**2
    chi2 = dx**2/vx + dy**2/vy
    return int((chi2 < 4.61).sum(axis=1).max())

def aperture_test(stars, ra, dec, dm, r_ap_deg, n_rand=300, seed=0, plx_sys=0.0, data_radius_deg=None):
    """stars: isochrone-selected DR11 stars matched to Gaia DR4 within data_radius_deg of (ra,dec).
    Selection: RUWE<1.4, parallax - 1/D < 3 sigma, |mu - mu_reflex| < 400 km/s/(4.74 D) + 3 sigma_mu.
    Returns N_sel, N_grp and their comparison-aperture p-values.

    data_radius_deg: radius of the Gaia cone the stars come from. Comparison apertures are drawn so
    that they lie wholly inside it (centre radius <= data_radius_deg - r_ap_deg). Without it (the
    original behaviour), apertures centred out to 0.75 deg with r_ap up to 0.2 deg reached 0.95 deg,
    beyond the 0.8 deg cone: about 40% of them were partly empty, which lowered the comparison
    counts and made p-values too small (review 2026-12-20)."""
    D = 10**((dm - 10)/5)
    rpm = reflex_pm(ra, dec, D)
    emu = np.hypot(stars.pmra_error, stars.pmdec_error)
    ok = ((stars.ruwe < 1.4) & (stars.parallax - 1/D < 3*stars.parallax_error) &
          (np.hypot(stars.pmra - rpm[0], stars.pmdec - rpm[1]) < 400/(4.74*D) + 3*emu))
    s = stars[ok]
    x, y = tangent(s.ra.values, s.dec.values, ra, dec)
    sm = 10/(4.74*D)
    pa, pd_, ea, ed = s.pmra.values, s.pmdec.values, s.pmra_error.values, s.pmdec_error.values
    def counts(cx, cy):
        k = np.hypot(x - cx, y - cy) < r_ap_deg
        return int(k.sum()), group_size(pa[k], pd_[k], ea[k], ed[k], sm)
    n_sel, n_grp = counts(0, 0)
    rng = np.random.default_rng(seed)
    r_hi = 0.75 if data_radius_deg is None else min(0.75, data_radius_deg - r_ap_deg)
    if r_hi <= 0.25:
        raise ValueError(f"aperture {r_ap_deg:.3f} deg too large for a {data_radius_deg} deg cone")
    rr = np.sqrt(rng.uniform(0.25**2, r_hi**2, n_rand)); th = rng.uniform(0, 2*np.pi, n_rand)
    R = np.array([counts(r*np.cos(t), r*np.sin(t)) for r, t in zip(rr, th)])
    p_sel = (1 + (R[:, 0] >= n_sel).sum())/(n_rand + 1); p_grp = (1 + (R[:, 1] >= n_grp).sum())/(n_rand + 1)
    # median PM of the largest group
    return dict(n_sel=n_sel, n_grp=n_grp, p_sel=float(p_sel), p_grp=float(p_grp),
                sel_med=float(np.median(R[:, 0])), grp_med=float(np.median(R[:, 1])), reflex=rpm)
