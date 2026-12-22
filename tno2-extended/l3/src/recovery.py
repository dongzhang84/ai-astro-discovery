"""Injection-recovery through the full pipeline: peaks in the inj search maps matched to fakes, then refinement and
vetting on the residual cube with the same fakes added on the fly, then the final cuts.
usage: recovery.py tag seed"""
import numpy as np, sys, os
from multiprocessing import Pool
from scipy.special import erf
sys.path.insert(0, os.path.dirname(__file__))
W = os.environ.get('TNO_WORK', '/Users/dong/Projects/tno2-blind/work/')
tag, seed = sys.argv[1], int(sys.argv[2])
C = None
def init():
    global C
    from refine import Cube
    from traj import nl_shape, KRATE
    C = Cube()
    if os.environ.get('NO_ONTHEFLY'):
        return
    fakes = np.load(W + f'fakes_{seed}.npy')
    dt = C.t - C.T0
    tracks = []
    for x0, y0, vx, vy, F in fakes:
        nl = nl_shape(x0, y0, C.t); g = abs(vx) / KRATE
        tracks.append((x0 + vx * dt + g * nl[:, 0], y0 + vy * dt + g * nl[:, 1], F))
    orig = C.load_box
    def lb(xs, ys, pad=5):
        orig(xs, ys, pad)
        bx, by = C.box; H, Wd = C.Rb.shape[1:]
        C.Rb = C.Rb.copy()
        s2 = 0.70 * np.sqrt(2)
        gx = np.arange(Wd) + bx; gy = np.arange(H) + by
        for fx, fy, F in tracks:
            if fx.max() < bx - 5 or fx.min() > bx + Wd + 5 or fy.max() < by - 5 or fy.min() > by + H + 5: continue
            for k in range(len(fx)):
                px = 0.5 * (erf((gx + 0.5 - fx[k]) / s2) - erf((gx - 0.5 - fx[k]) / s2))
                py = 0.5 * (erf((gy + 0.5 - fy[k]) / s2) - erf((gy - 0.5 - fy[k]) / s2))
                if px.max() < 1e-4 or py.max() < 1e-4: continue
                C.Rb[k] += F * py[:, None] * px[None]
    C.load_box = lb

def one(p):
    from refine_all import COLS
    q, s = C.refine(p[:4])
    if np.hypot(*(q[:2] - p[:2])) > 6 or np.hypot(*(q[2:4] - p[2:4])) > 0.5: q = p[:4]
    v = C.vet(q)
    return np.r_[p[:5], q, v['snr'], v['flux'], v['snr_noclip'], v['snr_o0'], v['snr_o1'], v['snr_q'], v['top3frac'], v['chi2r'], v['ncov']]

if __name__ == '__main__':
    from extract import peaks
    fakes = np.load(W + f'fakes_{seed}.npy')
    m = np.load(W + f'maps_{tag}.npz'); V = np.load(W + f'vgrid_{tag}.npy')
    B = np.where(np.isfinite(m['best']), m['best'], 0); I = m['ibest']
    # for each fake: best local value within 2 px of the true T0 position
    rows = []
    for f in fakes:
        xi, yi = int(round(f[0])), int(round(f[1]))
        if xi < 3 or yi < 3 or xi > 2044 or yi > 2044:
            rows.append([0, 0, 0, 0, 0]); continue
        sub = B[yi - 2:yi + 3, xi - 2:xi + 3]
        j = np.unravel_index(np.argmax(sub), sub.shape)
        v = V[I[yi - 2 + j[0], xi - 2 + j[1]]]
        rows.append([xi - 2 + j[1], yi - 2 + j[0], v[0], v[1], sub.max()])
    rows = np.array(rows)
    dv = np.hypot(rows[:, 2] - fakes[:, 2], rows[:, 3] - fakes[:, 3])
    cand = rows.copy()
    with Pool(14, initializer=init) as pool:
        out = np.array(pool.map(one, list(cand), chunksize=2))
    np.save(W + f'recovery_{tag}.npy', dict(fakes=fakes, search=rows, dv=dv, ref=out), allow_pickle=True)
    print('done')
