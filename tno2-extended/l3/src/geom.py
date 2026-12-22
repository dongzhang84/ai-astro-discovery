"""Geometry helpers: frame times, TESS positions, reference WCS, ecliptic conversions."""
import csv, warnings
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
warnings.filterwarnings('ignore')
D = '/Users/dong/Projects/tno2-blind/data/s0019_1-4/'
EPS = np.deg2rad(23.4392911)  # J2000 obliquity

def frames():
    r = list(csv.DictReader(open(D + 'frames.csv')))
    f = {k: np.array([float(x[k]) for x in r]) for k in
         ['tstart_btjd', 'tstop_btjd', 'jd_tdb_spacecraft', 'tess_x_au', 'tess_y_au', 'tess_z_au']}
    f['quality'] = np.array([int(x['quality']) for x in r])
    f['has_wcs'] = np.array([int(x['has_wcs']) for x in r])
    f['pos'] = np.stack([f['tess_x_au'], f['tess_y_au'], f['tess_z_au']], 1)
    return f

def refwcs():
    return WCS(fits.Header.fromfile(D + 'headers/0500.hdr'))

def radec_to_vec(ra, dec):
    ra, dec = np.deg2rad(ra), np.deg2rad(dec)
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], -1)

def vec_to_radec(v):
    v = np.asarray(v)
    r = np.linalg.norm(v, axis=-1)
    return np.rad2deg(np.arctan2(v[..., 1], v[..., 0])) % 360, np.rad2deg(np.arcsin(v[..., 2] / r))

def ecl_to_eq(v):
    c, s = np.cos(EPS), np.sin(EPS)
    x, y, z = v[..., 0], v[..., 1], v[..., 2]
    return np.stack([x, c * y - s * z, s * y + c * z], -1)

def eq_to_ecl(v):
    c, s = np.cos(EPS), np.sin(EPS)
    x, y, z = v[..., 0], v[..., 1], v[..., 2]
    return np.stack([x, c * y + s * z, -s * y + c * z], -1)
