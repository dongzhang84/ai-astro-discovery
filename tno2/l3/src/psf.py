"""Estimate PSF (Gaussian sigma) vs position from isolated Gaia stars in the template, and photometric zero point."""
import numpy as np, sys
sys.path.insert(0, 'src')
from geom import refwcs, D
from astropy.table import Table
from scipy.optimize import least_squares
from scipy.spatial import cKDTree
T = np.load('work/template.npy', mmap_mode='r')[0]
g = Table.read(D + 'gaia_G17.fits')
w = refwcs()
x, y = w.all_world2pix(g['ra'], g['dec'], 0)
G = np.array(g['phot_g_mean_mag']); RP = np.array(g['phot_rp_mean_mag'])
np.save('work/gaia_xy.npy', np.stack([x, y, G, RP], 1))
inb = (x > 10) & (x < 2037) & (y > 10) & (y < 2037)
tree = cKDTree(np.stack([x[G < 14.5], y[G < 14.5]], 1))
cnt = np.array([len(z) for z in tree.query_ball_point(np.stack([x, y], 1), 4)])
sel = np.where(inb & (G > 10) & (G < 12.5) & (cnt == 1))[0]
rng = np.random.default_rng(1); sel = rng.choice(sel, min(1500, len(sel)), replace=False)
yy, xx = np.mgrid[-4:5, -4:5]
out = []
for i in sel:
    xi, yi = int(round(x[i])), int(round(y[i]))
    st = np.asarray(T[yi-4:yi+5, xi-4:xi+5], float)
    def f(p):
        a, x0, y0, s, b = p
        return (a * np.exp(-((xx-x0)**2 + (yy-y0)**2) / (2*s*s)) + b - st).ravel()
    if True:
        r = least_squares(f, [st.max(), x[i]-xi, y[i]-yi, 0.9, np.median(st)])
    if False:
        continue
    a, x0, y0, s, b = r.x
    flux = 2*np.pi*a*s*s
    out.append([x[i], y[i], G[i], RP[i], abs(s), x0+xi-x[i], y0+yi-y[i], flux, st.sum()-81*b])
out = np.array(out)
np.save('work/psfstars.npy', out)
ok = (out[:, 4] > 0.3) & (out[:, 4] < 3)
o = out[ok]
print('N', len(o), 'sigma pct', np.percentile(o[:, 4], [10, 50, 90]))
print('centroid offsets med', np.median(o[:, 5]), np.median(o[:, 6]), 'std', np.std(o[:, 5]), np.std(o[:, 6]))
for qy in range(4):
    print([np.round(np.median(o[(o[:,0]//512==qx)&(o[:,1]//512==qy),4]),2) for qx in range(4)])
zp = o[:, 3] + 2.5*np.log10(o[:, 8]); zpg = o[:, 2] + 2.5*np.log10(o[:, 8])
print('ZP (RP, 9x9 aperture) median', np.median(zp), 'std', 1.4826*np.median(np.abs(zp-np.median(zp))))
print('ZP (G) median', np.median(zpg), 'std', 1.4826*np.median(np.abs(zpg-np.median(zpg))))
print('Gaussian-flux / ap-flux', np.median(o[:, 7]/o[:, 8]))
