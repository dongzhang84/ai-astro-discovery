"""Final completeness from the end-to-end injections (inj3 + inj4)."""
import numpy as np, sys
sys.path.insert(0, '/Users/dong/Projects/tno2-blind/src')
from cuts2 import passes
from scipy.optimize import minimize
F = []; R = []
for d_, tag in [('work_inj3', 'inj3'), ('work_inj4', 'inj4')]:
    d = np.load(f'/Users/dong/Projects/tno2-blind/{d_}/recovery_{tag}.npy', allow_pickle=True).item(); F.append(d['fakes']); R.append(d['ref'])
f = np.vstack(F); r = np.vstack(R)
corner = (f[:, 0] > 1500) & (f[:, 1] < 500); edge = (f[:, 0] < 5) | (f[:, 0] > 2042) | (f[:, 1] < 5) | (f[:, 1] > 2042)
pos_ok = np.hypot(r[:, 5] - f[:, 0], r[:, 6] - f[:, 1]) < 2.5; v_ok = np.hypot(r[:, 7] - f[:, 2], r[:, 8] - f[:, 3]) < 0.25
mag = 20.20 - 2.5 * np.log10(f[:, 4])
rec = passes(r, 13) & pos_ok & v_ok & ~corner & ~edge
print('n fakes', len(f))
print('| RP | V (≈RP+0.8) | n | recovered |')
for lo in np.arange(19.4, 22.2, 0.4):
    s = (mag >= lo) & (mag < lo + 0.4)
    if s.sum(): print(f'| {lo:.1f}–{lo+0.4:.1f} | {lo+0.8:.1f}–{lo+1.2:.1f} | {s.sum()} | {rec[s].mean():.2f} |')
print('by rate, RP < 20.6:')
for vlo, vhi in [(-14, -9.5), (-9.5, -6), (-6, -3), (-3, -1.5), (-1.5, -0.4)]:
    s = (mag < 20.6) & (f[:, 2] >= vlo) & (f[:, 2] < vhi)
    s2 = (mag >= 20.6) & (mag < 21.0) & (f[:, 2] >= vlo) & (f[:, 2] < vhi)
    print(f'  vx [{vlo},{vhi}) px/day: n={s.sum()} rec={rec[s].mean():.2f};   RP 20.6-21.0: n={s2.sum()} rec={rec[s2].mean():.2f}')
for lab, m in [('all rates', np.ones(len(f), bool)), ('-9.5<vx<-1.5', (f[:, 2] > -9.5) & (f[:, 2] < -1.5))]:
    x = mag[m]; y = rec[m]
    def nll(p):
        c = p[0] / (1 + np.exp((x - p[1]) / p[2])); c = np.clip(c, 1e-6, 1 - 1e-6); return -np.sum(y * np.log(c) + (1 - y) * np.log(1 - c))
    p = minimize(nll, [0.85, 20.6, 0.15], method='Nelder-Mead').x
    print(f'{lab}: n={m.sum()} plateau {p[0]:.2f}, 50%-of-plateau at RP {p[1]:.2f}, width {p[2]:.2f} mag; 50% absolute at RP {p[1] + p[2]*np.log(max(2*p[0]-1,1e-3)):.2f}')
