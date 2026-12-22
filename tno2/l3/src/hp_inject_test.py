"""Compare temporal high-pass options on a sub-region (rows 500-1100) with faint injected fakes."""
import os
import numpy as np, sys, time; sys.path.insert(0, '/Users/dong/Projects/tno2-blind/src')
from scipy import ndimage
from scipy.special import erf
from snrimg import stack_img
from search import shifts, setup
from traj import KRATE
W = os.environ.get('TNO_WORK', '/Users/dong/Projects/tno2-blind/work/')
t, T0, w, NLq = setup(); dt = t - T0
good = np.load(W + 'goodbins.npy'); ob = np.load(W + 'bins.npz')['ob'][good]
st = np.load(W + 'st.npy')[good]; s = np.load(W + 'sigp.npy'); mask = np.load(W + 'mask.npy'); K = np.load(W + 'kernel.npy')
y0, y1 = 500, 1100
R = np.asarray(np.load(W + 'res.npy', mmap_mode='r')[good, y0:y1]).astype(np.float32)
ivar = np.where(mask, 1 / s**2, 0)[y0:y1]; Phi = np.load(W + 'Phi.npy')[y0:y1]
rng = np.random.default_rng(5)
fakes = []
for i, yr in enumerate(range(60, 560, 25)):
    for xs in (150, 900, 1650):
        vx = [-0.7, -1.2, -2, -3, -4.5, -6.5, -9][(i + xs) % 7]
        fakes.append([xs + rng.uniform(-100, 100), yr + rng.uniform(-3, 3), vx, rng.uniform(-0.5, 0.5), 0.35])
fakes = np.array(fakes)
s2 = 0.7 * np.sqrt(2)
for x0, yy0, vx, vy, F in fakes:
    xs_ = x0 + vx * dt; ys_ = yy0 + vy * dt
    for k in range(len(t)):
        ix, iy = int(round(xs_[k])), int(round(ys_[k]))
        if ix < 5 or iy < 5 or ix > 2042 or iy > y1 - y0 - 6: continue
        gx = np.arange(ix - 4, ix + 5); gy = np.arange(iy - 4, iy + 5)
        px = 0.5 * (erf((gx + 0.5 - xs_[k]) / s2) - erf((gx - 0.5 - xs_[k]) / s2))
        py = 0.5 * (erf((gy + 0.5 - ys_[k]) / s2) - erf((gy - 0.5 - ys_[k]) / s2))
        R[k, iy - 4:iy + 5, ix - 4:ix + 5] += F * py[:, None] * px[None]
def psi_of(Rc):
    P = np.empty_like(Rc)
    for k in range(len(Rc)):
        p = ndimage.convolve(Rc[k] * ivar, K, mode='constant') / st[k]**2
        lim = 5 * np.sqrt(Phi) / st[k]; P[k] = np.clip(p, -lim, lim)
    return P
out = np.empty((y1 - y0, 2048), np.float32)
def evaluate(P, label):
    res = {}
    for vx in np.unique(fakes[:, 2]):
        fs = fakes[fakes[:, 2] == vx]
        vals = []
        for f in fs:
            dxq, dyq = shifts(f[2], f[3], dt, NLq); dyq[:] = np.rint(f[3] * dt).astype(np.int64)
            dxq[:] = np.rint(f[2] * dt).astype(np.int64)
            stack_img(P, dxq, dyq, w, Phi, out)
            z = out[100:-100, 200:1800]; z = z[np.isfinite(z)]
            med, sd = np.median(z), 1.4826 * np.median(np.abs(z - np.median(z)))
            yi, xi = int(round(f[1])), int(round(f[0]))
            vals.append((np.nanmax(out[yi - 1:yi + 2, xi - 1:xi + 2]) - med) / sd)
        res[vx] = np.round(np.mean(vals), 2)
    print(label, res, flush=True)
evaluate(psi_of(R), 'orig')
for win in [9, 13, 17, 25]:
    Rh = R.copy()
    for o in (0, 1):
        sel = np.where(ob == o)[0]
        Rh[sel] -= ndimage.median_filter(R[sel], size=(win, 1, 1), mode='nearest')
    evaluate(psi_of(Rh), f'median{win}')
