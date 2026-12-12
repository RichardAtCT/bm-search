import os, numpy as np, pandas as pd
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
off = pd.read_csv(f'{ROOT}/data/decam_ccd_offsets.csv')
off['ext'] = off['hdu:hdu_idx'].astype(int) + 1
OFF = off.set_index('ext')[['dx', 'dy']]
HX, HY = 0.2992/2, 0.1496/2  # CCD half-sizes on the sky (deg): long axis along RA

def needed(g, c):
    """(md5, ext) pairs whose CCD overlaps target CCD c of the mid-night exposure (dithers)."""
    g = g.sort_values('dateobs_center').reset_index(drop=True)
    r = g.iloc[len(g)//2]; cd = np.cos(np.radians(r.dec_center))
    tx, ty = r.ra_center*cd + OFF.dx[c], r.dec_center + OFF.dy[c]
    out = []
    for _, e in g.iterrows():
        ex, ey = e.ra_center*cd + OFF.dx.values, e.dec_center + OFF.dy.values
        ok = (abs(ex - tx) < 2*HX + 0.003) & (abs(ey - ty) < 2*HY + 0.003)
        exts = set(OFF.index[ok]) | {c}
        out += [(e.md5sum, j) for j in sorted(exts)]
    return out

