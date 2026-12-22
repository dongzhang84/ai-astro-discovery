"""Figure for L3: the whole CCD (S19 1-4) with the tracks of known objects (JPL Horizons, seen from TESS)
and what the blind session reported. Usage: l3_fig.py <blind data dir> <out.png>"""
import sys, csv, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, matplotlib.patheffects as pe
PE = [pe.withStroke(linewidth=3, foreground='white')]
from astropy.io import fits; from astropy.wcs import WCS; from astroquery.jplhorizons import Horizons
D, out = sys.argv[1], sys.argv[2]
F = np.load(f'{D}/flux.npy', mmap_mode='r'); img = np.array(F[576]); w = WCS(fits.Header.fromfile(f'{D}/headers/0576.hdr'))
K = [('2003 VS2', '84922', 19.6), ('Chaos', '19521', 20.8), ('TNO-2', '2010 WD81', 21.3), ('2018 RW137', '2018 RW137', 21.5),
     ('2003 YO179', '143991', 21.6), ('2003 UP292', '757460', 21.8), ('2024 XX49', '2024 XX49', 22.3), ('2025 BD4', '2025 BD4', 22.3)]
found = {'2003 VS2': 'A', 'Chaos': 'B', 'TNO-2': 'C', '2018 RW137': 'p1 (possible)'}
fig, ax = plt.subplots(figsize=(9, 9))
v = np.nanpercentile(img, [5, 99.5]); ax.imshow(np.arcsinh((img - v[0]) / 30), origin='lower', cmap='gray_r', vmin=0, vmax=np.arcsinh((v[1] - v[0]) / 30))
ax.add_patch(plt.Rectangle((1500, 0), 548, 500, fill=False, ec='orange', lw=1.2, ls='--'))
ax.text(1520, 20, 'excluded by the AI\n(scattered light)', color='darkorange', fontsize=9, va='bottom', fontweight='bold', path_effects=PE)
for name, tid, V in K:
    e = Horizons(id=tid, id_type='smallbody', location='@-95', epochs={'start': '2019-11-28', 'stop': '2019-12-23', 'step': '6h'}).ephemerides()
    x, y = w.all_world2pix(np.array(e['RA']), np.array(e['DEC']), 0); m = (x > 0) & (x < 2048) & (y > 0) & (y < 2048)
    c = 'tab:green' if name in found else 'tab:red'
    ax.plot(x[m], y[m], '-', color=c, lw=3, alpha=.8)
    lab = f'{name}  V {V}' + (f'  → {found[name]}' if name in found else '  (missed)')
    i = np.where(m)[0]; xm, ym = x[i].mean(), y[i].mean(); right = xm > 1400
    ax.text(xm + (-30 if right else 30), ym + 28, lab, color=c, fontsize=9.5, fontweight='bold', ha='right' if right else 'left', path_effects=PE)
for r in csv.DictReader(open('l3/results/objects.csv')):
    ax.plot(float(r['x']), float(r['y']), 'o', mfc='none', mec='tab:blue', ms=16, mew=1.5)
for r in csv.DictReader(open('l3/results/candidates.csv')):
    if r['verdict'] == 'possible': ax.plot(float(r['x']), float(r['y']), 'o', mfc='none', mec='tab:blue', ms=16, mew=1.5, ls='')
ax.set_xlim(0, 2048); ax.set_ylim(0, 2048); ax.set_xlabel('column (pixel)'); ax.set_ylabel('row (pixel)')
ax.set_title('TESS sector 19, camera 1, CCD 4 (12° × 12°)\nknown objects (JPL) and what the blind AI reported', fontsize=11)
ax.plot([], [], color='tab:green', lw=3, label='known, found by the AI'); ax.plot([], [], color='tab:red', lw=3, label='known, missed')
ax.plot([], [], 'o', mfc='none', mec='tab:blue', ms=10, label='AI position (mid-sector)'); ax.legend(loc='upper right', fontsize=9, framealpha=0.9)
fig.tight_layout(); fig.savefig(out, dpi=110, bbox_inches='tight'); print('wrote', out)
