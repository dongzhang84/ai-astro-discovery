"""Gaia DR3 stars (G < GMAX) covering one TESS CCD, from the VizieR mirror at Harvard (table I/355/gaiadr3).
Usage: python l3_gaia.py header.hdr GMAX out.fits"""
import sys, io, time, requests, numpy as np
from astropy.io import fits; from astropy.wcs import WCS; from astropy.table import Table
H = fits.Header.fromfile(sys.argv[1]); G = float(sys.argv[2]); w = WCS(H)
c = w.all_pix2world([[-20, -20], [2068, -20], [2068, 2068], [-20, 2068], [1024, 1024]], 0); ra0, de0 = c[4]
wd = (np.ptp(c[:4, 0]) * np.cos(np.radians(de0)) + 1); ht = np.ptp(c[:4, 1]) + 1
COL = ['Source', 'RA_ICRS', 'DE_ICRS', 'pmRA', 'pmDE', 'Gmag', 'BPmag', 'RPmag']
t = time.time()
def tile(ij):
    i, j = ij; n = 4; dra = wd/np.cos(np.radians(de0))/n; dde = ht/n
    ra = ra0 - wd/np.cos(np.radians(de0))/2 + (i+.5)*dra; de = de0 - ht/2 + (j+.5)*dde
    for k in range(4):
        try:
            r = requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv', timeout=1800, params={'-source': 'I/355/gaiadr3', '-c': f'{ra:.6f} {de:+.6f}', '-c.bd': f'{dra*np.cos(np.radians(de))+.05:.4f}x{dde+.05:.4f}', 'Gmag': f'<{G}', '-out': ','.join(COL), '-out.max': 'unlimited', '-oc.form': 'dec'})
            r.raise_for_status(); break
        except Exception:
            if k == 3: raise
            time.sleep(10)
    L = [l for l in r.text.splitlines() if l and not l.startswith('#')]
    print('tile', i, j, len(L)-3, f'{time.time()-t:.0f} s', flush=True)
    if len(L) <= 3: return None
    assert L[0].split('\t') == COL, L[0]
    fl = lambda v: float(v) if v.strip() else np.nan; R_ = [x.split('\t') for x in L[3:]]
    return Table([np.array([int(x[0]) for x in R_])] + [np.array([fl(x[k]) for x in R_]) for k in range(1, 8)], names=COL)
from concurrent.futures import ThreadPoolExecutor; from astropy.table import vstack, unique
with ThreadPoolExecutor(8) as ex: P = [p for p in ex.map(tile, [(i, j) for i in range(4) for j in range(4)]) if p is not None]
T = unique(vstack(P), keys='Source')
x, y = w.all_world2pix(np.asarray(T['RA_ICRS'], float), np.asarray(T['DE_ICRS'], float), 0); k = (x > -20) & (x < 2068) & (y > -20) & (y < 2068); T = T[k]
T.rename_columns(COL, ['source_id', 'ra', 'dec', 'pmra', 'pmdec', 'phot_g_mean_mag', 'phot_bp_mean_mag', 'phot_rp_mean_mag'])
T.write(sys.argv[3], overwrite=True); print(f'{len(T)} stars, G<{G}, {time.time()-t:.0f} s')
