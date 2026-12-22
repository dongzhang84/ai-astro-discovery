"""TNO-2 从 TESS 看到的位置（二体质心轨道 + 光行时 + TESS 实际位置）。"""
import json, os, numpy as np
from astropy.time import Time
from astropy.coordinates import get_body_barycentric, SkyCoord
import astropy.units as u
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.environ.get('TNO_DATA', os.path.join(HERE, '..', 'data'))   # L1 的切图放在另一个目录
GM = 0.01720209895**2*(1+1/1047.3486+1/3497.9+1/22902.9+1/19412.2+1/332946)
C = 173.1446326847; EPS = np.radians(84381.448/3600)
def bary(jd, o):
    jd = np.atleast_1d(jd).astype(float); M = np.radians(o['M0'])+np.sqrt(GM/o['a']**3)*(jd-o['epoch']); E = M+o['e']*np.sin(M)
    for _ in range(30): E = E-(E-o['e']*np.sin(E)-M)/(1-o['e']*np.cos(E))
    O, w, i = np.radians([o['Om'], o['w'], o['i']]); x = o['a']*(np.cos(E)-o['e']); y = o['a']*np.sqrt(1-o['e']**2)*np.sin(E)
    cO, sO, cw, sw, ci, si = np.cos(O), np.sin(O), np.cos(w), np.sin(w), np.cos(i), np.sin(i)
    return np.c_[(cO*cw-sO*sw*ci)*x+(-cO*sw-sO*cw*ci)*y, (sO*cw+cO*sw*ci)*x+(-sO*sw+cO*cw*ci)*y, sw*si*x+cw*si*y]
def ecl2eq(v): c, s = np.cos(EPS), np.sin(EPS); return np.c_[v[:, 0], c*v[:, 1]-s*v[:, 2], s*v[:, 1]+c*v[:, 2]]
def eq2ecl(v): c, s = np.cos(EPS), np.sin(EPS); return np.c_[v[:, 0], c*v[:, 1]+s*v[:, 2], -s*v[:, 1]+c*v[:, 2]]
def sun(jd): return eq2ecl(get_body_barycentric('sun', Time(np.atleast_1d(jd), format='jd', scale='tdb')).xyz.to_value(u.au).T)
def tess(jd):
    """TESS 的质心位置（赤道，au），取自 JPL Horizons，按 6 小时格点缓存后插值。"""
    from astroquery.jplhorizons import Horizons
    from scipy.interpolate import CubicSpline
    a, b = np.floor(np.min(jd))-1, np.ceil(np.max(jd))+1; fn = f'{DATA}/orbit/tess_{a:.0f}_{b:.0f}.npy'
    if not os.path.exists(fn):
        t = Horizons(id='-95', location='@0', epochs=dict(start=f'JD{a}', stop=f'JD{b}', step='6h'), id_type=None).vectors(refplane='earth')
        np.save(fn, np.column_stack([np.asarray(t[k], float) for k in ('datetime_jd', 'x', 'y', 'z')]))
    T = np.load(fn); return CubicSpline(T[:, 0], T[:, 1:])(np.atleast_1d(jd))
def radec(jd, o):
    ob = tess(jd); tau = 0.33*np.ones(len(np.atleast_1d(jd)))
    for _ in range(4): d = ecl2eq(bary(jd-tau, o))-ob; D = np.linalg.norm(d, axis=1); tau = D/C
    return np.degrees(np.arctan2(d[:, 1], d[:, 0])) % 360, np.degrees(np.arcsin(d[:, 2]/D)), D
def tile(s, k):
    """第 k 块切图；200 秒扇区合并后用只含 WCS 和 TIMECORR 的 _meta 文件。"""
    m = f'{DATA}/cutouts/s{s:04d}_tile{k}_meta.fits'; return m if os.path.exists(m) else m.replace('_meta', '')
def load(): return json.load(open(f'{DATA}/orbit/orbit.json'))
if __name__ == '__main__':
    from tess_stars2px import tess_stars2px_function_entry as s2p
    o = load(); R = np.array(o['tess_xyz']); S = {19: ('2019-11-28', '2019-12-23'), 59: ('2022-11-27', '2022-12-23'), 73: ('2023-12-07', '2024-01-03')}
    mid = np.array([np.mean(Time(list(v)).jd) for v in S.values()])
    from scipy.optimize import least_squares
    fits = []
    for name, X in (('质心', R), ('日心', R+sun(mid))):
        f = least_squares(lambda q: (bary(mid, dict(a=62.645, e=.45106, i=16.4004, Om=q[0], w=q[1], M0=q[2], epoch=o['epoch']))-X).ravel(), [o['Om'], o['w'], 307.65], x_scale=[.01]*3)
        fits.append((f.cost, f.x)); print(f'假设标记点是{name}坐标: Ω={f.x[0]:.4f} ω={f.x[1]:.4f} M0={f.x[2]:.4f}  残差 (au)', np.round(np.linalg.norm(f.fun.reshape(-1, 3), axis=1), 5))
    q = min(fits, key=lambda z: z[0])[1]; o.update(a=62.645, e=.45106, i=16.4004, Om=q[0], w=q[1], M0=q[2]); json.dump(o, open(f'{DATA}/orbit/orbit.json', 'w'), indent=1)
    for s, v in S.items():
        a, b = Time(list(v)).jd; jd = np.linspace(a, b, 53); ra, de, D = radec(jd, o); k = len(jd)//2
        c = SkyCoord(ra[k]*u.deg, de[k]*u.deg); r = np.linalg.norm(bary(jd[k], o)-sun(jd[k]))
        out = [s2p(1, ra[j], de[j], trySector=s) for j in (0, k, -1)]; q = [(int(z[4][0]), int(z[5][0]), round(float(z[6][0]), 1), round(float(z[7][0]), 1)) for z in out]
        L = np.hypot(q[2][2]-q[0][2], q[2][3]-q[0][3])
        print(f'S{s}: 中点 RA={ra[k]:.4f} Dec={de[k]:+.4f}  b={c.galactic.b.deg:+.1f}  r={r:.1f} Δ={D[k]:.1f}  相机-CCD {q[k and 1][0]}-{q[1][1]}  像素 起{q[0][2:]} 中{q[1][2:]} 终{q[2][2:]}  移动 {L:.0f} 像素')
