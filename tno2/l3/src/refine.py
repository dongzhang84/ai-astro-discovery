"""Forced-photometry along a trajectory on the detrended residual cube; sub-pixel refinement; vetting stats."""
import numpy as np, sys, os
from scipy.optimize import minimize
from scipy.special import erf
sys.path.insert(0, os.path.dirname(__file__))
from traj import nl_shape, parallax_track, KRATE
W = os.environ.get('TNO_WORK', '/Users/dong/Projects/tno2-blind/work/')
SIG = 0.70
HW = 3

class Cube:
    def __init__(self):
        self.R = np.load(W + 'res.npy', mmap_mode='r')
        self.good = np.load(W + 'goodbins.npy')
        b = np.load(W + 'bins.npz'); self.t = b['t'][self.good]; self.ob = b['ob'][self.good]
        tr = np.load(W + 'traj.npz'); self.T0 = float(tr['T0'])
        st = np.load(W + 'st.npy')[self.good]
        self.sigp = np.load(W + 'sigp.npy'); self.mask = np.load(W + 'mask.npy')
        self.st = st
        self._nl = {}

    def nl(self, x0, y0):
        key = (int(x0) // 128, int(y0) // 128)
        if key not in self._nl:
            self._nl[key] = nl_shape(key[0] * 128 + 64, key[1] * 128 + 64, self.t)
        return self._nl[key]

    def track(self, p, gamma=None):
        x0, y0, vx, vy = p[:4]
        g = abs(vx) / KRATE if gamma is None else gamma
        nl = self.nl(x0, y0); dt = self.t - self.T0
        return x0 + vx * dt + g * nl[:, 0], y0 + vy * dt + g * nl[:, 1]

    def load_box(self, xs, ys, pad=HW + 2):
        x0, x1 = int(np.floor(xs.min())) - pad, int(np.ceil(xs.max())) + pad + 1
        y0, y1 = int(np.floor(ys.min())) - pad, int(np.ceil(ys.max())) + pad + 1
        x0, y0 = max(x0, 0), max(y0, 0); x1, y1 = min(x1, 2048), min(y1, 2048)
        self.box = (x0, y0)
        self.Rb = np.asarray(self.R[self.good, y0:y1, x0:x1])
        iv = np.where(self.mask[y0:y1, x0:x1], 1 / self.sigp[y0:y1, x0:x1]**2, 0)
        self.ivb = iv[None] / self.st[:, None, None]**2

    def phot(self, xs, ys, clip=5.0, bins=None):
        """per-bin PSF flux numerators/denominators. xs,ys for bins `bins` (default all). Returns num, den"""
        bx, by = self.box
        T = len(xs); num = np.zeros(T); den = np.zeros(T)
        H, Wd = self.Rb.shape[1:]
        bins = np.arange(T) if bins is None else np.asarray(bins)
        for j in range(T):
            k = bins[j]
            cx, cy = xs[j] - bx, ys[j] - by
            ix, iy = int(round(cx)), int(round(cy))
            if ix - HW < 0 or iy - HW < 0 or ix + HW >= Wd or iy + HW >= H:
                continue
            gx = np.arange(ix - HW, ix + HW + 1); gy = np.arange(iy - HW, iy + HW + 1)
            s2 = SIG * np.sqrt(2)
            px = 0.5 * (erf((gx + 0.5 - cx) / s2) - erf((gx - 0.5 - cx) / s2))
            py = 0.5 * (erf((gy + 0.5 - cy) / s2) - erf((gy - 0.5 - cy) / s2))
            P = py[:, None] * px[None]
            r = self.Rb[k, iy - HW:iy + HW + 1, ix - HW:ix + HW + 1]
            iv = self.ivb[k, iy - HW:iy + HW + 1, ix - HW:ix + HW + 1]
            n = (P * r * iv).sum(); d = (P * P * iv).sum()
            if d > 0 and clip:
                n = np.clip(n, -clip * np.sqrt(d), clip * np.sqrt(d))
            num[j] = n; den[j] = d
        return num, den

    def snr(self, p, gamma=None, sel=None):
        xs, ys = self.track(p, gamma)
        num, den = self.phot(xs, ys)
        if sel is not None: num, den = num[sel], den[sel]
        D = den.sum()
        return (num.sum() / np.sqrt(D) if D > 0 else 0.0), (num.sum() / D if D > 0 else 0.0), D

    def refine(self, p, free_gamma=False):
        p = np.array(p, float)
        xs, ys = self.track(p)
        # load box generous enough for refinement
        self.load_box(np.r_[xs - 6, xs + 6], np.r_[ys - 6, ys + 6])
        if free_gamma:
            f = lambda q: -self.snr(q[:4], gamma=q[4])[0]
            q0 = np.r_[p, abs(p[2]) / KRATE]
            r = minimize(f, q0, method='Nelder-Mead',
                         options=dict(initial_simplex=q0 + np.diag([0.5, 0.5, 0.02, 0.02, 0.005]) * np.r_[[1]*5][None].repeat(5, 0)[:5]
                                      if False else None, xatol=1e-3, fatol=1e-3, maxiter=2000))
            return r.x, -r.fun
        f = lambda q: -self.snr(q)[0]
        sim = np.vstack([p, p + [0.4, 0, 0, 0], p + [0, 0.4, 0, 0], p + [0, 0, 0.02, 0], p + [0, 0, 0, 0.02]])
        r = minimize(f, p, method='Nelder-Mead', options=dict(initial_simplex=sim, xatol=1e-3, fatol=1e-3, maxiter=1000))
        return r.x, -r.fun

    def vet(self, p, gamma=None):
        xs, ys = self.track(p, gamma)
        num, den = self.phot(xs, ys, clip=0)
        numc, _ = self.phot(xs, ys)
        out = {}
        D = den.sum()
        out['snr'] = numc.sum() / np.sqrt(D); out['flux'] = numc.sum() / D
        out['snr_noclip'] = num.sum() / np.sqrt(D)
        for o in (0, 1):
            s = self.ob == o
            out[f'snr_o{o}'] = numc[s].sum() / np.sqrt(den[s].sum()) if den[s].sum() > 0 else 0
            out[f'flux_o{o}'] = numc[s].sum() / den[s].sum() if den[s].sum() > 0 else 0
        # quarters in time
        q = np.array_split(np.arange(len(xs)), 4)
        out['snr_q'] = [numc[i].sum() / np.sqrt(den[i].sum()) if den[i].sum() > 0 else 0 for i in q]
        # per-bin significance; fraction of total from the top 3 bins
        z = np.where(den > 0, num / np.sqrt(np.maximum(den, 1e-30)), 0)
        contrib = np.sort(np.where(den > 0, numc, 0))[::-1]
        out['top3frac'] = contrib[:3].sum() / max(numc.sum(), 1e-9)
        f_t = np.where(den > 0, num / np.maximum(den, 1e-30), 0); e_t = np.where(den > 0, 1 / np.sqrt(np.maximum(den, 1e-30)), np.inf)
        ok = den > 0
        out['chi2r'] = float(np.sum(((f_t[ok] - out['flux']) / e_t[ok])**2) / max(ok.sum() - 1, 1))
        out['ncov'] = int(ok.sum())
        out['z'] = z; out['xs'] = xs; out['ys'] = ys
        return out

    def stamp(self, p, gamma=None, hw=10, sel=None):
        xs, ys = self.track(p, gamma)
        self.load_box(np.r_[xs - hw - 1, xs + hw + 1], np.r_[ys - hw - 1, ys + hw + 1], pad=1)
        bx, by = self.box
        acc = np.zeros((2 * hw + 1, 2 * hw + 1)); wacc = np.zeros_like(acc)
        for k in range(len(xs)):
            if sel is not None and not sel[k]: continue
            ix, iy = int(round(xs[k])) - bx, int(round(ys[k])) - by
            if ix - hw < 0 or iy - hw < 0 or ix + hw >= self.Rb.shape[2] or iy + hw >= self.Rb.shape[1]: continue
            iv = self.ivb[k, iy - hw:iy + hw + 1, ix - hw:ix + hw + 1]
            r = self.Rb[k, iy - hw:iy + hw + 1, ix - hw:ix + hw + 1]
            acc += np.clip(r * np.sqrt(iv), -5, 5) * np.sqrt(iv); wacc += iv
        return np.where(wacc > 0, acc / np.maximum(wacc, 1e-30), 0), wacc
