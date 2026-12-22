"""L3: which TESS CCD (sectors 1-26, 30-min FFIs) holds the most known trans-Neptunian objects bright enough for TESS?
Known objects: JPL SBDB (data/sbdb/tno.json). Positions at mid-sector by two-body propagation; V ~ H + 5 log10(r*Delta).
Output: ranked list of (sector, camera, CCD) with the objects on it. This list is the answer key: never give it to a blind session."""
import json, sys, numpy as np
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from tess_stars2px import tess_stars2px_function_entry as t2p
K2 = 0.01720209895**2; EPS = np.radians(23.4392911)
d = json.load(open(sys.argv[1] if __name__ == "__main__" else "../tno2/data/sbdb/tno.json")); rows = []
for r in d['data']:
    try: rows.append((r[0].strip(), *[float(x) for x in r[1:9]]))
    except (TypeError, ValueError): pass
names = np.array([r[0] for r in rows]); E = np.array([r[1:] for r in rows]); E = E[:, :]; a, e, i, O, w, M0, ep, H = E.T
def helio(jd):
    ii, OO, ww = np.radians([i, O, w]); M = np.radians(M0) + np.sqrt(K2/a**3)*(jd-ep); Ea = M.copy()
    for _ in range(60): Ea = Ea - (Ea - e*np.sin(Ea) - M)/(1 - e*np.cos(Ea))
    x, y = a*(np.cos(Ea)-e), a*np.sqrt(1-e*e)*np.sin(Ea); cO, sO, cw, sw, ci, si = np.cos(OO), np.sin(OO), np.cos(ww), np.sin(ww), np.cos(ii), np.sin(ii)
    X = (cO*cw-sO*sw*ci)*x + (-cO*sw-sO*cw*ci)*y; Y = (sO*cw+cO*sw*ci)*x + (-sO*sw+cO*cw*ci)*y; Z = sw*si*x + cw*si*y
    return np.stack([X, np.cos(EPS)*Y - np.sin(EPS)*Z, np.sin(EPS)*Y + np.cos(EPS)*Z], 1)   # equatorial
def radec(jd):
    t = Time(jd, format='jd', scale='tdb'); S = get_body_barycentric('sun', t).xyz.to_value('au'); Ea = get_body_barycentric('earth', t).xyz.to_value('au')
    h = helio(jd); g = h + S - Ea; D = np.linalg.norm(g, axis=1); r = np.linalg.norm(h, axis=1)
    return np.degrees(np.arctan2(g[:, 1], g[:, 0])) % 360, np.degrees(np.arcsin(g[:, 2]/D)), r, D
ok = (e < 1) & np.isfinite(H) & (a > 0)
if __name__ == '__main__':
    out = []
    for s in range(1, 27):
        jd = Time('2018-08-08').jd + (s-1)*27.4
        ra, de, r, D = radec(jd); V = H + 5*np.log10(r*D)
        ra2, de2, _, _ = radec(jd+1); rate = np.hypot((ra2-ra)*np.cos(np.radians(de)), de2-de)*3600/21   # TESS pixels per day
        k = np.where(ok & (V < 21.5))[0]
        res = t2p(np.arange(len(k)), ra[k], de[k], trySector=s)
        for j, sec, cam, ccd, col, row in zip(res[0], res[3], res[4], res[5], res[6], res[7]):
            if sec == s and 45 < col < 2092 and 1 < row < 2048: out.append((int(s), int(cam), int(ccd), str(names[k[j]]), round(float(V[k[j]]), 2), round(float(r[k[j]]), 1), round(float(rate[k[j]]), 2)))
    from collections import defaultdict
    g = defaultdict(list)
    for o in out: g[o[:3]].append(o[3:])
    rank = sorted(g.items(), key=lambda x: -len(x[1]))
    json.dump([[list(k), v] for k, v in rank], open(sys.argv[2], 'w'), indent=0)
    for k, v in rank[:15]: print('sector %2d cam %d ccd %d: %2d objects, V<21: %d  ' % (*k, len(v), sum(x[1] < 21 for x in v)), sorted(v, key=lambda x: x[1])[:6])
