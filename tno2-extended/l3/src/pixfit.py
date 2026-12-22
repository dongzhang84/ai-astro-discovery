"""Fit 3-D straight-line barycentric motion (with light time) directly to the pixel data by maximising the
stacked PSF-photometry SNR. Profile over distance rho (and radial velocity rdot), report SNR profile,
bound-orbit constraint and elements."""
import numpy as np, sys, os, warnings
warnings.filterwarnings('ignore')
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(__file__))
from refine import Cube
from fit_orbit import model, elements, obs_pos, basis
from geom import refwcs
W = os.environ.get('TNO_WORK', '/Users/dong/Projects/tno2-blind/work/')
FN = 1.55
wcs = refwcs()
C = Cube()

def pix_track(q, rho, rdot):
    a0, d0, ra_dot, de_dot = q
    ra, dec, X0, V = model([a0, d0, rho, ra_dot, de_dot], C.t, C.T0, rdot)
    x, y = wcs.all_world2pix(ra, dec, 0)
    return x, y, X0, V

def snr_of(q, rho, rdot, clip=5.0):
    x, y, _, _ = pix_track(q, rho, rdot)
    num, den = C.phot(x, y, clip=clip)
    return num.sum() / np.sqrt(den.sum()), num.sum() / den.sum()

def initial(p):
    """convert pixel solution (x0,y0,vx,vy) to angles+rates"""
    x0, y0, vx, vy = p
    a0, d0 = wcs.all_pix2world([[x0, y0]], 0)[0]
    a1, d1 = wcs.all_pix2world([[x0 + vx, y0 + vy]], 0)[0]
    return np.array([a0, d0, np.deg2rad(a1 - a0) * np.cos(np.deg2rad(d0)), np.deg2rad(d1 - d0)])

def run(name, p, rhos, rdots=(0.0,)):
    xs, ys = C.track(p); C.load_box(np.r_[xs - 10, xs + 10], np.r_[ys - 10, ys + 10])
    q0 = initial(p)
    O0 = obs_pos(np.array([C.T0 - 0.5, C.T0 + 0.5]))
    Odot = O0[1] - O0[0]
    u, ea, ed = basis(q0[0], q0[1])
    rows = []
    for rdot in rdots:
        for rho in rhos:
            q = q0 + np.r_[0, 0, Odot @ ea / rho, Odot @ ed / rho]
            # with distance fixed, the angular rates differ from the pixel-linear fit; optimise
            f = lambda z: -snr_of(z, rho, rdot)[0]
            sc = np.array([3e-5, 3e-5, 1e-6, 1e-6])
            sim = np.vstack([q] + [q + np.eye(4)[i] * sc[i] * 10 for i in range(4)])
            r = minimize(f, q, method='Nelder-Mead', options=dict(initial_simplex=sim, xatol=1e-9, fatol=1e-4, maxiter=3000))
            q = r.x
            x, y, X0, V = pix_track(q, rho, rdot)
            el = elements(X0, V)
            s, F = snr_of(q, rho, rdot)
            sn, Fn = snr_of(q, rho, rdot, clip=0)
            rows.append([rdot, rho, s, F, sn, Fn, el['R'], el['a'], el['e'], el['i'], float(el['E'] < 0), *q])
            # print(name, np.round(rows[-1][:10], 3), flush=True)
    return np.array(rows)

if __name__ == '__main__':
    objs = {'A': [685.79, 710.83, -4.048, -0.138], 'B': [1175.49, 228.66, -3.707, 0.189], 'C': [386.33, 1733.91, -2.637, -0.021]}
    which = sys.argv[1] if len(sys.argv) > 1 else 'ABC'
    out = {}
    for k in which:
        rhos = np.r_[np.arange(20, 60, 1.0), np.arange(60, 130, 4.0)] if k != 'A' else np.arange(28, 44, 0.5)
        rows = run(k, np.array(objs[k]), rhos, rdots=(-0.002, 0.0, 0.002))
        out[k] = rows
        r0 = rows[rows[:, 0] == 0]
        s2 = rows[:, 2]**2; lnL = (s2 - s2.max()) / (2 * FN**2)
        b = np.argmax(s2)
        ok = lnL > -0.5
        okb = ok & (rows[:, 10] > 0)
        print(f'{k}: best rho {rows[b,1]:.1f} (rdot {rows[b,0]}) SNR {rows[b,2]:.2f}  1sig rho {rows[ok,1].min():.1f}-{rows[ok,1].max():.1f}; '
              f'bound&1sig rho {rows[okb,1].min() if okb.any() else np.nan}-{rows[okb,1].max() if okb.any() else np.nan}')
        for r_, l_ in zip(rows, lnL):
            if l_ > -2.5 and r_[0] == 0: print('   ', np.round(r_[:11], 3), round(l_, 2))
    np.save(W + f'pixfit_{which}.npy', out, allow_pickle=True)
