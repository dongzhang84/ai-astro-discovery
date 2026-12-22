"""Profile likelihood of the parallax amplitude gamma=1/d using the full trajectory model on the pixel data.
lnL ~ SNR^2/2 / f^2 with noise inflation f=1.55 (empirical)."""
import numpy as np, sys, os
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(__file__))
from refine import Cube
W = os.environ.get('TNO_WORK', '/Users/dong/Projects/tno2-blind/work/')
FN = 1.55
C = Cube()
objs = {'A': [685.79, 710.83, -4.048, -0.138], 'B': [1175.49, 228.66, -3.707, 0.189], 'C': [386.33, 1733.91, -2.637, -0.021]}
res = {}
for k, p in objs.items():
    p = np.array(p)
    xs, ys = C.track(p); C.load_box(np.r_[xs - 8, xs + 8], np.r_[ys - 8, ys + 8])
    prof = []
    q = p.copy()
    for g in np.r_[0.0, np.linspace(0.005, 0.08, 31), 0.1, 0.12]:
        f = lambda z: -C.snr(z, gamma=g)[0]
        sim = np.vstack([q, q + [0.3, 0, 0, 0], q + [0, 0.3, 0, 0], q + [0, 0, 0.02, 0], q + [0, 0, 0, 0.02]])
        r = minimize(f, q, method='Nelder-Mead', options=dict(initial_simplex=sim, xatol=1e-4, fatol=1e-4, maxiter=1500))
        prof.append([g, -r.fun, *r.x])
    prof = np.array(prof)
    s2 = prof[:, 1]**2
    lnL = (s2 - s2.max()) / (2 * FN**2)
    gb = prof[np.argmax(s2), 0]
    ok = lnL > -0.5
    print(k, 'best gamma', gb, 'd', 1 / gb if gb > 0 else np.inf, '1-sigma gamma range', prof[ok, 0].min(), prof[ok, 0].max(),
          'd range', 1 / prof[ok, 0].max(), (1 / prof[ok, 0].min() if prof[ok, 0].min() > 0 else np.inf))
    print('   ', ' '.join(f'{g:.3f}:{l:.1f}' for g, l in zip(prof[:, 0], lnL)))
    res[k] = prof
np.save(W + 'gamma_profiles.npy', res, allow_pickle=True)
