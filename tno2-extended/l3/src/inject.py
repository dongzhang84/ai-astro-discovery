"""Create psi_inj.npy = psi + matched-filtered synthetic moving sources. usage: inject.py seed"""
import numpy as np, sys, os
from scipy import ndimage
from scipy.special import erf
sys.path.insert(0, os.path.dirname(__file__))
from traj import nl_shape, KRATE
W = os.environ.get('TNO_WORK', '/Users/dong/Projects/tno2-blind/work/')
seed = int(sys.argv[1]); rng = np.random.default_rng(seed)
VX = (-9.5, -1.0) if len(sys.argv) < 3 else (float(sys.argv[2]), float(sys.argv[3]))
FL = (0.08, 1.5) if len(sys.argv) < 5 else (float(sys.argv[4]), float(sys.argv[5]))
tr = np.load(W + 'traj.npz'); t = tr['t']; T0 = float(tr['T0']); dt = t - T0
st = np.load(W + 'st.npy')[np.load(W + 'goodbins.npy')]
sigp = np.load(W + 'sigp.npy'); mask = np.load(W + 'mask.npy')
ivar = np.where(mask, 1 / sigp**2, 0).astype(np.float32)
K = np.load(W + 'kernel.npy'); Phi = np.load(W + 'Phi.npy')
fakes = []
for yr in range(30, 2048 - 30, 40):
    for xs in range(int(rng.uniform(0, 400)), 2048, 400 if VX[0] > -10 else 520):
        x0 = xs + rng.uniform(0, 1); y0 = yr + rng.uniform(-8, 8)
        vx = rng.uniform(*VX); vy = rng.uniform(-0.8, 0.8)
        flux = np.exp(rng.uniform(np.log(FL[0]), np.log(FL[1])))
        fakes.append([x0, y0, vx, vy, flux])
fakes = np.array(fakes)
psi = np.load(W + 'psi.npy')
s2 = 0.70 * np.sqrt(2); HW = 6
for x0, y0, vx, vy, F in fakes:
    g = abs(vx) / KRATE; nl = nl_shape(x0, y0, t)
    xs = x0 + vx * dt + g * nl[:, 0]; ys = y0 + vy * dt + g * nl[:, 1]
    for k in range(len(t)):
        ix, iy = int(round(xs[k])), int(round(ys[k]))
        if ix - HW < 0 or iy - HW < 0 or ix + HW >= 2048 or iy + HW >= 2048: continue
        gx = np.arange(ix - HW, ix + HW + 1); gy = np.arange(iy - HW, iy + HW + 1)
        px = 0.5 * (erf((gx + 0.5 - xs[k]) / s2) - erf((gx - 0.5 - xs[k]) / s2))
        py = 0.5 * (erf((gy + 0.5 - ys[k]) / s2) - erf((gy - 0.5 - ys[k]) / s2))
        img = F * py[:, None] * px[None] * ivar[iy - HW:iy + HW + 1, ix - HW:ix + HW + 1]
        d = ndimage.convolve(img, K, mode='constant') / st[k]**2
        # note: per-bin clip in the real psi is +-5 sigma; fakes here are far below that per bin
        psi[k, iy - HW:iy + HW + 1, ix - HW:ix + HW + 1] += d
np.save(W + 'psi_inj.npy', psi)
np.save(W + f'fakes_{seed}.npy', fakes)
print(len(fakes), 'fakes injected')
