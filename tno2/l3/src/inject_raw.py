"""End-to-end injection: add synthetic movers to the binned residual cube BEFORE detrending (resid_bin), in a separate
work directory, so that the detrend/noise-model/cleaning steps act on them exactly as on real objects.
usage: inject_raw.py outdir seed vxmin vxmax fluxmin fluxmax"""
import numpy as np, sys, os
from scipy.special import erf
sys.path.insert(0, os.path.dirname(__file__))
from traj import nl_shape, KRATE
MAIN = '/Users/dong/Projects/tno2-blind/work/'
out = sys.argv[1]; seed = int(sys.argv[2]); VX = (float(sys.argv[3]), float(sys.argv[4])); FL = (float(sys.argv[5]), float(sys.argv[6]))
os.makedirs(out, exist_ok=True)
for f in ['bins.npz', 'template.npy', 'kernel.npy']:
    if not os.path.exists(out + f): os.symlink(MAIN + f, out + f)
rng = np.random.default_rng(seed)
b = np.load(MAIN + 'bins.npz'); t = b['t']; T0 = float(np.load(MAIN + 'traj.npz')['T0']); dt = t - T0
fakes = []
for yr in range(30, 2048 - 30, 40):
    for xs in range(int(rng.uniform(0, 400)), 2048, 520):
        fakes.append([xs + rng.uniform(0, 1), yr + rng.uniform(-8, 8), rng.uniform(*VX), rng.uniform(-0.8, 0.8),
                      np.exp(rng.uniform(np.log(FL[0]), np.log(FL[1])))])
fakes = np.array(fakes)
R = np.load(MAIN + 'resid_bin.npy')
s2 = 0.70 * np.sqrt(2); HW = 5
for x0, y0, vx, vy, F in fakes:
    g = abs(vx) / KRATE; nl = nl_shape(x0, y0, t)
    xs = x0 + vx * dt + g * nl[:, 0]; ys = y0 + vy * dt + g * nl[:, 1]
    for k in range(len(t)):
        ix, iy = int(round(xs[k])), int(round(ys[k]))
        if ix - HW < 0 or iy - HW < 0 or ix + HW >= 2048 or iy + HW >= 2048: continue
        gx = np.arange(ix - HW, ix + HW + 1); gy = np.arange(iy - HW, iy + HW + 1)
        px = 0.5 * (erf((gx + 0.5 - xs[k]) / s2) - erf((gx - 0.5 - xs[k]) / s2))
        py = 0.5 * (erf((gy + 0.5 - ys[k]) / s2) - erf((gy - 0.5 - ys[k]) / s2))
        R[k, iy - HW:iy + HW + 1, ix - HW:ix + HW + 1] += F * py[:, None] * px[None]
np.save(out + 'resid_bin.npy', R)
np.save(out + f'fakes_{seed}.npy', fakes)
print(len(fakes), 'fakes')
