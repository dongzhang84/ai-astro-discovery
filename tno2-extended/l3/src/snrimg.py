"""Full SNR image for a single velocity (used for noise calibration and diagnostics)."""
import numpy as np, numba as nb, sys, os
sys.path.insert(0, os.path.dirname(__file__))
from search import shifts, setup
W = os.environ.get('TNO_WORK', '/Users/dong/Projects/tno2-blind/work/')

@nb.njit(parallel=True, fastmath=True, cache=True)
def stack_img(psi, dxq, dyq, w, Phi, out):
    T, H, Wd = psi.shape
    wtot = w.sum()
    for y in nb.prange(H):
        S = np.zeros(Wd, np.float32); S2 = np.zeros(Wd, np.float32); Dw = np.zeros(Wd + 1, np.float32)
        qy = 1 if y >= 1024 else 0
        for t in range(T):
            for hx in range(2):
                q = 2 * qy + hx
                yy = y + dyq[q, t]
                if yy < 0 or yy >= H: continue
                dx = dxq[q, t]
                x0 = hx * 1024; x1 = x0 + 1024
                if x0 + dx < 0: x0 = -dx
                if x1 + dx > Wd: x1 = Wd - dx
                if x1 <= x0: continue
                wt = w[t]
                for x in range(x0, x1):
                    S[x] += psi[t, yy, x + dx]; S2[x] += Phi[yy, x + dx] * wt
                Dw[x0] += w[t]; Dw[x1] -= w[t]
        acc = 0.0
        for x in range(Wd):
            acc += Dw[x]
            out[y, x] = S[x] / np.sqrt(S2[x]) if (acc >= 0.5 * wtot and S2[x] > 0) else np.nan

if __name__ == '__main__':
    t, T0, w, NLq = setup(); dt = t - T0
    psi = np.load(W + os.environ.get('PSI', 'psi.npy')); Phi = np.load(W + 'Phi.npy')
    rng = np.random.default_rng(0)
    out = np.empty((2048, 2048), np.float32)
    res = []
    for i in range(12):
        vx, vy = rng.uniform(-10, -0.5), rng.uniform(-1.5, 1.5)
        dxq, dyq = shifts(vx, vy, dt, NLq)
        stack_img(psi, dxq, dyq, w, Phi, out)
        z = out[np.isfinite(out)]
        zc = out[300:1800, 100:1500]; zc = zc[np.isfinite(zc)]
        mad = 1.4826 * np.median(np.abs(z - np.median(z)))
        res.append([vx, vy, np.median(z), np.std(z), mad, 1.4826 * np.median(np.abs(zc - np.median(zc)))])
        print(np.round(res[-1], 3), 'frac>5', (z > 5).mean(), 'frac<-5', (z < -5).mean(), flush=True)
    for vx, vy in [(-4.0, 0.0)]:
        dxq, dyq = shifts(vx, vy, dt, NLq); stack_img(psi, dxq, dyq, w, Phi, out); np.save(W + 'snrimg_m4.npy', out)
