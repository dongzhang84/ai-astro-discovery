"""Fit straight-line barycentric 3-D motion (gravity negligible over 25 d at >10 au; checked) with light-time to
chunk astrometry. Parameters: alpha0, delta0 (topocentric direction at t0), rho (distance from TESS at t0, au),
transverse angular rates (rad/day), radial velocity rdot (au/day, fixed on a grid since it is poorly constrained).
Reports distance vs rdot, bound-orbit range, circular-orbit solution, inclination estimates, H."""
import numpy as np, sys, os
from scipy.optimize import least_squares
sys.path.insert(0, os.path.dirname(__file__))
from geom import frames, radec_to_vec, vec_to_radec, eq_to_ecl, ecl_to_eq
W = os.environ.get('TNO_WORK', '/Users/dong/Projects/tno2-blind/work/')
CAU = 173.1446327  # au/day
GM = 2.9591220828e-4
F = frames()
def obs_pos(t):
    return np.stack([np.interp(t, F['jd_tdb_spacecraft'], F['pos'][:, k]) for k in range(3)], -1)

def basis(a, d):
    a, d = np.deg2rad(a), np.deg2rad(d)
    u = np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
    ea = np.array([-np.sin(a), np.cos(a), 0.0])
    ed = np.array([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])
    return u, ea, ed

def model(p, t, t0, rdot):
    a0, d0, rho, ra_dot, de_dot = p
    O0 = obs_pos(np.array([t0]))[0]
    u, ea, ed = basis(a0, d0)
    X0 = O0 + rho * u
    V = rho * (ra_dot * ea + de_dot * ed) + rdot * u
    O = obs_pos(t)
    X = X0[None] + V[None] * (t - t0)[:, None]
    for _ in range(3):  # light time
        tau = np.linalg.norm(X - O, axis=1) / CAU
        X = X0[None] + V[None] * ((t - tau) - t0)[:, None]
    ra, dec = vec_to_radec(X - O)
    return ra, dec, X0, V

def resid(p, t, ra, dec, t0, rdot, sig):
    mra, mdec, _, _ = model(p, t, t0, rdot)
    dra = ((ra - mra + 180) % 360 - 180) * np.cos(np.deg2rad(dec)) * 3600
    ddec = (dec - mdec) * 3600
    return np.r_[dra, ddec] / sig

def fit(a, t0, rdot=0.0, sig=None, p0=None):
    t, ra, dec = a[:, 0], a[:, 8], a[:, 9]
    if sig is None: sig = np.ones(2 * len(t)) * 3.0
    if p0 is None:
        i0 = np.argmin(abs(t - t0))
        p0 = [ra[i0], dec[i0], 40.0, 0.0, 0.0]
        # initial angular rates from linear fit
        cra = np.polyfit(t - t0, ra, 1); cde = np.polyfit(t - t0, dec, 1)
        p0 = [cra[1], cde[1], 40.0, np.deg2rad(cra[0]) * np.cos(np.deg2rad(dec[i0])), np.deg2rad(cde[0])]
    best = None
    for rho0 in [10, 20, 40, 80, 200]:
        q0 = list(p0); q0[2] = rho0
        r = least_squares(resid, q0, args=(t, ra, dec, t0, rdot, sig), x_scale=[1e-4, 1e-4, 10, 1e-5, 1e-5],
                          bounds=([-np.inf, -90, 2, -1, -1], [np.inf, 90, 3000, 1, 1]))
        if best is None or r.cost < best.cost: best = r
    return best

def elements(X0, V):
    """heliocentric ~ barycentric osculating elements (ecliptic)"""
    r = eq_to_ecl(X0); v = eq_to_ecl(V)
    R = np.linalg.norm(r); v2 = v @ v
    h = np.cross(r, v); H = np.linalg.norm(h)
    E = v2 / 2 - GM / R
    a = -GM / (2 * E) if E < 0 else np.inf
    ev = np.cross(v, h) / GM - r / R; e = np.linalg.norm(ev)
    inc = np.rad2deg(np.arccos(h[2] / H))
    return dict(R=R, a=a, e=e, i=inc, E=E)

def analyse(name, a, t0, flux, flux_err):
    out = {}
    # first pass: unit weights to get the scatter, then renormalise
    r = fit(a, t0)
    n = len(a)
    res = r.fun * 3.0
    sig_arcsec = np.sqrt(np.sum(res**2) / (2 * n - 5))
    sig = np.ones(2 * n) * sig_arcsec
    r = fit(a, t0, sig=sig, p0=r.x)
    J = r.jac; cov = np.linalg.inv(J.T @ J)
    p = r.x; perr = np.sqrt(np.diag(cov))
    out['astrom_rms_arcsec'] = sig_arcsec
    out['rdot0'] = (p, perr)
    _, _, X0, V = model(p, a[:, 0], t0, 0.0)
    el0 = elements(X0, V)
    # scan radial velocity over bound range
    scan = []
    for rdot in np.linspace(-0.006, 0.006, 25):
        rr = fit(a, t0, rdot=rdot, sig=sig, p0=p)
        _, _, X0r, Vr = model(rr.x, a[:, 0], t0, rdot)
        el = elements(X0r, Vr)
        scan.append([rdot, rr.x[2], 2 * rr.cost, el['R'], el['a'], el['e'], el['i'], el['E'] < 0])
    scan = np.array(scan)
    # circular-orbit solution: choose rdot such that e is minimal among bound solutions
    bound = scan[scan[:, 7] > 0]
    circ = bound[np.argmin(bound[:, 5])] if len(bound) else None
    out['scan'] = scan; out['circ'] = circ; out['el0'] = el0
    return out

if __name__ == '__main__':
    tr = np.load(W + 'traj.npz'); t0 = float(tr['T0'])
    for k in 'ABC':
        a = np.load(W + f'astrom_{k}.npy')
        o = analyse(k, a, t0, None, None)
        p, pe = o['rdot0']
        print(f'== {k}: rms {o["astrom_rms_arcsec"]:.2f}"  RA0 {p[0]:.5f}±{pe[0]*3600:.1f}"  Dec0 {p[1]:.5f}±{pe[1]*3600:.1f}"  '
              f'rho(rdot=0) {p[2]:.2f}±{pe[2]:.2f} au  R {o["el0"]["R"]:.2f} a {o["el0"]["a"]:.1f} e {o["el0"]["e"]:.2f} i {o["el0"]["i"]:.1f}')
        print('   rdot   rho    chi2   R     a      e     i   bound')
        for s in o['scan'][::3]: print('  ', np.round(s, 3))
        print('   circular-ish:', np.round(o['circ'], 3))
        np.save(W + f'orbit_{k}.npy', dict(p=p, pe=pe, scan=o['scan'], circ=o['circ'], rms=o['astrom_rms_arcsec']), allow_pickle=True)
