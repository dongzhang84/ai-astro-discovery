"""Chunked astrometry along a refined trajectory: for each ~1-day chunk, fit a pixel offset (dx,dy) maximising the
PSF-photometry SNR; returns times, pixel positions, RA/Dec (frame-specific WCS), chunk SNR, flux."""
import numpy as np, sys, os, warnings
warnings.filterwarnings('ignore')
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(__file__))
from refine import Cube
from geom import frames, D
from astropy.io import fits
from astropy.wcs import WCS
W = os.environ.get('TNO_WORK', '/Users/dong/Projects/tno2-blind/work/')

def chunk_astrometry(C, p, gamma=None, nb=8):
    xs, ys = C.track(p, gamma)
    C.load_box(np.r_[xs - 6, xs + 6], np.r_[ys - 6, ys + 6])
    out = []
    idx = np.arange(len(xs))
    # chunks of nb consecutive bins within the same orbit
    for o in (0, 1):
        io = idx[C.ob == o]
        for ch in np.array_split(io, max(1, round(len(io) / nb))):
            def f(d):
                num, den = C.phot(xs[ch] + d[0], ys[ch] + d[1], clip=0, bins=ch)
                return -num.sum() / np.sqrt(den.sum()) if den.sum() > 0 else 0
            r = minimize(f, [0, 0], method='Nelder-Mead', options=dict(initial_simplex=[[0, 0], [0.3, 0], [0, 0.3]], xatol=1e-3, fatol=1e-4))
            num, den = C.phot(xs[ch] + r.x[0], ys[ch] + r.x[1], clip=0, bins=ch)
            tm = C.t[ch].mean()
            # position at mean time of chunk = mean of track positions (track is ~linear within a day) + offset
            out.append([tm, xs[ch].mean() + r.x[0], ys[ch].mean() + r.x[1], -r.fun, num.sum() / den.sum(), len(ch), r.x[0], r.x[1]])
    return np.array(out)

_wcs = {}
def pix2radec(tm, x, y):
    f = frames()
    i = int(np.argmin(np.abs(f['jd_tdb_spacecraft'] - tm)))
    while not f['has_wcs'][i]: i += 1
    if i not in _wcs:
        _wcs[i] = WCS(fits.Header.fromfile(D + f'headers/{i:04d}.hdr'))
    return _wcs[i].all_pix2world([[x, y]], 0)[0]

if __name__ == '__main__':
    C = Cube()
    objs = {'A': [685.79, 710.83, -4.048, -0.138], 'B': [1175.49, 228.66, -3.707, 0.189], 'C': [386.33, 1733.91, -2.637, -0.021]}
    NB = {'A': 8, 'B': 16, 'C': 16}
    for k, p in objs.items():
        a = chunk_astrometry(C, np.array(p), nb=NB[k])
        rd = np.array([pix2radec(r[0], r[1], r[2]) for r in a])
        a = np.c_[a, rd]
        np.save(W + f'astrom_{k}.npy', a)
        print(k, len(a), 'chunk snr med', np.median(a[:, 3]).round(1), 'offsets rms', np.std(a[:, 6]).round(3), np.std(a[:, 7]).round(3))
