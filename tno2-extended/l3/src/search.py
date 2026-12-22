"""Shift-and-stack search over a velocity grid. For every pixel keep max and min SNR over velocities.
usage: search.py tag vxmin vxmax vymin vymax step"""
import numpy as np, numba as nb, time, sys, os
sys.path.insert(0, os.path.dirname(__file__))
from traj import nl_shape, KRATE
W = os.environ.get('TNO_WORK', '/Users/dong/Projects/tno2-blind/work/')

@nb.njit(parallel=True, fastmath=True, cache=True)
def stack_update(psi, dxq, dyq, w, Phis, vi, best, ibest, worst, iworst):
    T, H, Wd = psi.shape
    wtot = w.sum()
    for y in nb.prange(H):
        S = np.zeros(Wd, np.float32)
        S2 = np.zeros(Wd, np.float32)
        Dw = np.zeros(Wd + 1, np.float32)
        qy = 1 if y >= 1024 else 0
        for t in range(T):
            for hx in range(2):
                q = 2 * qy + hx
                yy = y + dyq[q, t]
                if yy < 0 or yy >= H:
                    continue
                dx = dxq[q, t]
                x0 = hx * 1024; x1 = x0 + 1024
                if x0 + dx < 0: x0 = -dx
                if x1 + dx > Wd: x1 = Wd - dx
                if x1 <= x0:
                    continue
                wt = w[t]
                for x in range(x0, x1):
                    S[x] += psi[t, yy, x + dx]
                    S2[x] += Phis[yy, x + dx] * wt
                Dw[x0] += w[t]; Dw[x1] -= w[t]
        acc = 0.0
        for x in range(Wd):
            acc += Dw[x]
            if acc < 0.5 * wtot or S2[x] <= 0:
                continue
            snr = S[x] / np.sqrt(S2[x])
            if snr > best[y, x]:
                best[y, x] = snr; ibest[y, x] = vi
            if snr < worst[y, x]:
                worst[y, x] = snr; iworst[y, x] = vi

def shifts(vx, vy, dt, NLq):
    g = abs(vx) / KRATE
    dxq = np.rint(vx * dt[None] + g * NLq[:, :, 0]).astype(np.int64)
    dyq = np.rint(vy * dt[None] + g * NLq[:, :, 1]).astype(np.int64)
    return dxq, dyq

def setup():
    tr = np.load(W + 'traj.npz'); t = tr['t']; T0 = float(tr['T0'])
    st = np.load(W + 'st.npy'); good = np.load(W + 'goodbins.npy')
    w = (1 / st[good]**2).astype(np.float32)
    NLq = np.stack([nl_shape(xc, yc, t) for yc in (512, 1536) for xc in (512, 1536)])  # q = 2*qy+qx
    return t, T0, w, NLq

if __name__ == '__main__':
    tag = sys.argv[1]
    vxmin, vxmax, vymin, vymax, step = map(float, sys.argv[2:7])
    t, T0, w, NLq = setup()
    dt = t - T0
    vxs = np.arange(vxmin, vxmax + 1e-9, step); vys = np.arange(vymin, vymax + 1e-9, step)
    V = np.array([(a, b) for a in vxs for b in vys])
    np.save(W + f'vgrid_{tag}.npy', V)
    print('nvel', len(V), flush=True)
    t0 = time.time()
    psi = np.load(W + os.environ.get('PSI', 'psi.npy')); assert psi.shape[0] == len(t), (psi.shape, len(t)); Phis = np.load(W + 'Phi.npy')  # exact per-pixel Phi, stacked along the track
    print('loaded', time.time() - t0, flush=True)
    best = np.full((2048, 2048), -np.inf, np.float32); worst = np.full((2048, 2048), np.inf, np.float32)
    ibest = np.zeros((2048, 2048), np.int32); iworst = np.zeros((2048, 2048), np.int32)
    t0 = time.time()
    for i, (vx, vy) in enumerate(V):
        dxq, dyq = shifts(vx, vy, dt, NLq)
        stack_update(psi, dxq, dyq, w, Phis, i, best, ibest, worst, iworst)
        if i % 200 == 0 or i == len(V) - 1:
            print(i, vx, vy, f'{time.time()-t0:.1f}s', flush=True)
            np.savez(W + f'maps_{tag}.npz', best=best, ibest=ibest, worst=worst, iworst=iworst, done=i)
    print('finished', time.time() - t0)
