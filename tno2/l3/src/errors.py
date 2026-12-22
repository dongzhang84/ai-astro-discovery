"""Fisher-matrix errors of (x0,y0,vx,vy) from the curvature of lnL = SNR^2/(2 f^2), f=1.55 (empirical noise inflation)."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(__file__))
from refine import Cube
W = os.environ.get('TNO_WORK', '/Users/dong/Projects/tno2-blind/work/')
C = Cube(); FN = 1.55
objs = {'A': [685.79, 710.83, -4.048, -0.138], 'B': [1175.49, 228.66, -3.707, 0.189], 'C': [386.33, 1733.91, -2.637, -0.021],
        'p1': [1314.95, 1538.44, -4.21, -0.23]}
out = {}
for k, p in objs.items():
    p = np.array(p); q, s = C.refine(p)
    xs, ys = C.track(q); C.load_box(np.r_[xs - 8, xs + 8], np.r_[ys - 8, ys + 8])
    f = lambda z: C.snr(z, clip=None)[0] if False else C.snr(z)[0]
    h = np.array([0.15, 0.15, 0.01, 0.01])
    L = lambda z: f(z)**2 / (2 * FN**2)
    H = np.zeros((4, 4)); L0 = L(q)
    for i in range(4):
        for j in range(i, 4):
            ei = np.eye(4)[i] * h[i]; ej = np.eye(4)[j] * h[j]
            H[i, j] = H[j, i] = (L(q + ei + ej) - L(q + ei - ej) - L(q - ei + ej) + L(q - ei - ej)) / (4 * h[i] * h[j])
    cov = np.linalg.inv(-H)
    err = np.sqrt(np.abs(np.diag(cov)))
    out[k] = dict(p=q, snr=s, err=err)
    print(k, np.round(q, 3), 'snr', round(s, 2), 'err', np.round(err, 4))
np.save(W + 'track_errors.npy', out, allow_pickle=True)
