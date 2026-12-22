"""画 TNO-2 在切图里的预测路径。用法: python plot_track.py 19 out.png"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import ephem
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from tess_stars2px import tess_stars2px_function_entry as s2p
s = int(sys.argv[1]); z = np.load(f'{ephem.DATA}/cutouts/s{s:04d}_mosaic.npz'); T = z['time']; ok = np.isfinite(T)
t = np.linspace(np.nanmin(T), np.nanmax(T), 25); ra, de, _ = ephem.radec(t+2457000, ephem.load())
p = np.array([[float(q[6][0]), float(q[7][0])] for q in (s2p(1, a, d, trySector=s) for a, d in zip(ra, de))])
x, y = p[:, 0]-z['col0'], p[:, 1]-z['row0']; im = np.median(z['flux'][ok][::20], axis=0)
plt.figure(figsize=(6, 5.4)); plt.imshow(np.log10(im), origin='lower', cmap='gray'); plt.colorbar(label='log10 flux (e-/s)')
plt.plot(x, y, 'r-', lw=1.2); plt.plot(x[0], y[0], 'go', ms=5, label='start'); plt.plot(x[-1], y[-1], 'bs', ms=5, label='end')
plt.legend(); plt.xlabel('column (cutout pixel)'); plt.ylabel('row (cutout pixel)'); plt.title(f'Sector {s}: predicted path of TESS TNO-2'); plt.tight_layout(); plt.savefig(sys.argv[2], dpi=130)
print('路径长度 %.1f 像素；离切图边缘最近 %.0f 像素' % (np.hypot(*np.diff(p, axis=0).T).sum(), min(x.min(), y.min(), im.shape[1]-x.max(), im.shape[0]-y.max())))
