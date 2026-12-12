"""Build an MPC ADES PSV report from out/astrometry.csv for selected objects.
usage: make_ades.py OUT.psv TAG[,TAG...] [--submitter "R. Atkinson"]
One obsBlock per field (observers differ by program). Positions are half-night shift-and-stack
measurements (independent exposures per stack), flagged with note K. rmsRA/rmsDec = fit error
(+) 0.15" systematic floor. Magnitudes are pipeline-zero-point stack photometry, rmsMag ~1.0857/SNR."""
import sys, argparse
import numpy as np, pandas as pd
from astropy.time import Time

ap = argparse.ArgumentParser()
ap.add_argument('out'); ap.add_argument('tags'); ap.add_argument('--submitter', default='R. Atkinson')
a = ap.parse_args()
ROOT = '/home/user/sed'
A = pd.read_csv(f'{ROOT}/out/astrometry.csv').drop_duplicates(['tag', 'night', 'sub'], keep='last')
tags = a.tags.split(',')
A = A[A.tag.isin(tags)].sort_values(['tag', 'mjd'])
MAG = pd.read_csv('/tmp/mpc_mags.csv').set_index(['tag', 'night'])  # tag,night,mag,band from candidate tables
FIELD = {  # observers / astrometric reference from the archive headers (OBSERVER, ASTRMREF)
    'walker2': dict(observers=['A. Walker'], astCat='Gaia3', prog='2017A-0210'),
    's82b': dict(observers=['A. Broussard', 'S. Lee'], astCat='Gaia2', prog='2020B-0201'),
    's82a': dict(observers=['A. Broussard', 'S. Lee'], astCat='Gaia2', prog='2020B-0201'),
    'chies2': dict(observers=['A. Chies Santos', 'W. Schoenell'], astCat='Gaia3', prog='2017A-0911'),
}
cols = ['trkSub', 'mode', 'stn', 'obsTime', 'ra', 'dec', 'rmsRA', 'rmsDec', 'astCat', 'mag', 'rmsMag', 'band', 'disc', 'notes', 'remarks']
lines = ['# version=2017']
for field, g in A.groupby('field', sort=False):
    F = FIELD[field]
    lines += ['# observatory', '! mpcCode W84', '# submitter', f'! name {a.submitter}',
              '# observers'] + [f'! name {o}' for o in F['observers']] + [
              '# measurers', f'! name {a.submitter}',
              '# telescope', '! name Blanco 4-m', '! design Reflector', '! aperture 4.0', '! detector CCD',
              '# comment', f'! line Archival DECam instcal images (NOIRLab Astro Data Archive, program {F["prog"]}).',
              '! line Positions from independent half-night digital-tracking stacks, Gaussian PSF fit on pipeline WCS.',
              '|'.join(cols)]
    first = set()
    for _, r in g.iterrows():
        trk = f'RA{r.tag}'[:8]
        t = Time(r.mjd, format='mjd', scale='utc').isot[:23] + 'Z'
        rms = np.hypot([r.sigma_x_as, r.sigma_y_as], 0.15)
        mg = MAG.loc[(r.tag, r.night)]
        disc = '*' if trk not in first else ''; first.add(trk)
        row = dict(trkSub=trk, mode='CCD', stn='W84', obsTime=t, ra=f'{r.ra:.6f}', dec=f'{r.dec:+.6f}',
                   rmsRA=f'{rms[0]:.3f}', rmsDec=f'{rms[1]:.3f}', astCat=F['astCat'], mag=f'{mg.mag:.1f}',
                   rmsMag=f'{min(1.0857/max(r.snr, 1), 0.5):.2f}', band=mg.band, disc=disc, notes='K',
                   remarks=f'stack of {int(r.n_exp)} exposures')
        lines.append('|'.join(row[c] for c in cols))
open(a.out, 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
