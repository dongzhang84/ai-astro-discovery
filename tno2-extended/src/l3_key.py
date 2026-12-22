"""Answer key for the L3 run: every known object from the JPL list (V < 22.5) that falls on the CCD during the sector,
with its pixel track (per-frame WCS), V magnitude and motion. Kept out of the blind folder."""
import sys, json, csv, numpy as np
sys.path.insert(0, 'src'); from l3_pick import radec, names, ok, H   # noqa (reuses the propagation)
from astropy.io import fits; from astropy.wcs import WCS
D = sys.argv[1]; R = list(csv.DictReader(open(f'{D}/frames.csv')))
idx = [i for i in range(0, len(R), 24) if R[i]['has_wcs'] == '1']
out = {}
for i in idx:
    jd = float(R[i]['jd_tdb_spacecraft']); ra, de, r, dd = radec(jd); V = H + 5*np.log10(r*dd)
    w = WCS(fits.Header.fromfile(f'{D}/headers/{i:04d}.hdr')); c0 = w.all_pix2world([[1024, 1024]], 0)[0]
    sep = np.degrees(np.arccos(np.clip(np.sin(np.radians(de))*np.sin(np.radians(c0[1])) + np.cos(np.radians(de))*np.cos(np.radians(c0[1]))*np.cos(np.radians(ra-c0[0])), -1, 1)))
    k = np.where(ok & (V < 22.5) & (sep < 9.5))[0]
    x, y = w.all_world2pix(ra[k], de[k], 0, quiet=True); m = (x > -5) & (x < 2053) & (y > -5) & (y < 2053)
    for j, xx, yy in zip(k[m], x[m], y[m]): out.setdefault(str(names[j]), []).append((i, jd, float(xx), float(yy), float(V[j]), float(r[j])))
rows = []
for n, t in out.items():
    t = np.array(t); v = np.polyfit(t[:, 1], t[:, 2:4], 1)[0] if len(t) > 2 else [np.nan, np.nan]
    rows.append(dict(name=n, frames_on_ccd=len(t)*24, V=round(t[:, 4].mean(), 2), r_au=round(t[:, 5].mean(), 1), x_mid=round(t[len(t)//2, 2], 1), y_mid=round(t[len(t)//2, 3], 1), jd_mid=round(t[len(t)//2, 1], 3), vx_pix_day=round(v[0], 3), vy_pix_day=round(v[1], 3)))
rows.sort(key=lambda r: r['V'])
with open(sys.argv[2], 'w', newline='') as f: w = csv.DictWriter(f, fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)
for r in rows: print(r)
