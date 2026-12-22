"""Trajectory model: pixel(t) = p0 + v*(t-T0) + gamma*NL(t), gamma=1/d [1/au].
NL(t) = non-linear part (after removing best linear fit) of the parallactic pixel track of a
static object, per unit gamma, evaluated at the CCD centre."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(__file__))
from geom import frames, refwcs, radec_to_vec, vec_to_radec
W = os.environ.get('TNO_WORK', '/Users/dong/Projects/tno2-blind/work/')
KRATE = 160.0  # px/day * au : |vx| ~ KRATE*gamma for TNOs near opposition (static 174, circular 147)

def parallax_track(xc, yc, tt, d, f=None, w=None, iref=None):
    f = f or frames(); w = w or refwcs()
    t = f['jd_tdb_spacecraft']; P = f['pos']
    iref = iref if iref is not None else np.argmin(np.abs(t - tt.mean()))
    ra, dec = w.all_pix2world([[xc, yc]], 0)[0]
    X = P[iref] + d * radec_to_vec(ra, dec)
    Pt = np.stack([np.interp(tt, t, P[:, k]) for k in range(3)], 1)
    r, dd = vec_to_radec(X[None] - Pt)
    return np.array(w.all_world2pix(np.stack([r, dd], 1), 0))

def nl_shape(xc, yc, tt, d=40.0):
    px = parallax_track(xc, yc, tt, d)
    A = np.stack([np.ones_like(tt), tt - tt.mean()], 1)
    c = np.linalg.lstsq(A, px, rcond=None)[0]
    return (px - A @ c) * d  # per unit gamma

if __name__ == '__main__':
    b = np.load(W + 'bins.npz'); good = np.load(W + 'goodbins.npy')
    tt = b['t'][good]
    T0 = 0.5 * (tt.min() + tt.max())
    nl = nl_shape(1024, 1024, tt)
    np.savez(W + 'traj.npz', t=tt, T0=T0, NL=nl)
    print('T0', T0, 'NL max per gamma', np.abs(nl).max(0), ' at 40au', np.abs(nl).max(0) / 40)
    for xc, yc in [(100, 100), (1900, 100), (100, 1900), (1900, 1900)]:
        n2 = nl_shape(xc, yc, tt)
        print(xc, yc, 'max diff at 40au', np.abs(n2 - nl).max(0) / 40)
    for d in [15, 100]:
        n3 = nl_shape(1024, 1024, tt, d)
        print('d', d, 'scaling err (px)', np.abs(n3 - nl).max(0) / d)
