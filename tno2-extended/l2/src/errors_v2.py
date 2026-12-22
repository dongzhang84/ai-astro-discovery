"""Codex review item 3 (post-hoc): how large is the real uncertainty on the semi-major axis?
Uses the 25 detections of find_v2.py (identical to the first pass) and the N-body model of nbody.py.
  A  first-pass fit (independent errors, 0.08" floor)
  B  leave-one-night-out with the final weights, normalised by the predicted uncertainty
  C  errors shared within a night: per-night covariance sg^2 I + s_n^2 11^T, s_n by maximum likelihood
  D  jackknife and bootstrap over nights (no error model needed)
  E  sensitivity to the TESS prior width; PS1-only minus joint a, with its bootstrap spread"""
from nbody import *; import json
rng = np.random.default_rng(42)
b = np.load('work2/best_v2.npz')['rows']; b = b[np.argsort(b[:, 5])]; mj = b[:, 5]
sg = np.hypot(np.maximum(np.hypot(b[:, 3], b[:, 4])/2**.5, .02), .08)
night = np.floor(mj).astype(int); NI = np.unique(night)
def a_of(p): return elements(p)[0]
def a_err(p, c, n=2000): q = rng.multivariate_normal(p, c, n); return np.std([a_of(x) for x in q])
out = {}

# A
p, c, r, z = fit(mj, b[:, 1], b[:, 2], sg)
out['A_first_pass'] = dict(a=a_of(p), a_err=a_err(p, c), chi2=float(((r/sg[:, None])**2).sum()), n=int(r.size))
print('A', out['A_first_pass'])

# B  leave one night out, final weights
def jac_pred(p, m, h=None):
    h = np.sqrt(np.diag(CV))*1e-2; a0, d0 = predN(p, m); J = []
    for i in range(6):
        q = p.copy(); q[i] += h[i]; a1, d1 = predN(q, m); J.append(np.r_[(a1-a0)*np.cos(np.radians(d0)), d1-d0]*3600/h[i])
    return np.array(J).T
L = []; aj = []
for n in NI:
    k = night != n; p1, c1, _, _ = fit(mj[k], b[k, 1], b[k, 2], sg[k]); aj.append(a_of(p1))
    m = mj[~k]; a1, d1 = predN(p1, m); cd = np.cos(np.radians(d1))
    off = np.array([((b[~k, 1]-a1)*cd*3600).mean(), ((b[~k, 2]-d1)*3600).mean()])
    J = jac_pred(p1, m); nk = len(m); Jm = np.array([J[:nk].mean(0), J[nk:].mean(0)])
    S = Jm @ c1 @ Jm.T + np.eye(2)*(sg[~k]**2).sum()/nk**2
    L.append((int(n), nk, *off.round(3), float(off @ np.linalg.solve(S, off)), *np.sqrt(np.diag(S)).round(3)))
    print('B night %d n=%d offset %.3f %.3f  chi2(2) %.2f  pred sig %.3f %.3f' % L[-1])
chi = np.array([x[4] for x in L]); out['B_loo'] = dict(chi2_sum=float(chi.sum()), dof=2*len(NI), max_offset=float(max(np.hypot(x[2], x[3]) for x in L)), nights=L)
print('B sum chi2 %.1f / %d' % (chi.sum(), 2*len(NI)))

# C  night-correlated errors, maximum likelihood over s_n (same s_n for RA and Dec)
def fitC(sn, prior=1., idx=None):
    idx = np.arange(len(mj)) if idx is None else idx
    m, ra, de, s = mj[idx], b[idx, 1], b[idx, 2], sg[idx]; nt = night[idx]; ob = obs(m); cd = np.cos(np.radians(de))
    W = []
    for n in np.unique(nt):
        k = np.where(nt == n)[0]; Cn = np.diag(s[k]**2) + sn**2; W.append((k, np.linalg.inv(np.linalg.cholesky(Cn)), np.linalg.slogdet(Cn)[1]))
    def res(zz):
        a, d = predN(P0 + LC @ zz, None, ob); R = np.stack([(ra-a)*cd, de-d], 1)*3600
        return np.concatenate([np.r_[(Li @ R[k, 0]), (Li @ R[k, 1])] for k, Li, _ in W] + [zz/prior])
    s_ = least_squares(res, np.zeros(6), x_scale=np.full(6, .3), diff_step=1e-3)
    J = s_.jac; cov = LC @ np.linalg.inv(J.T @ J) @ LC.T; pp = P0 + LC @ s_.x
    nll = .5*(s_.fun**2).sum() + sum(2*ld for _, _, ld in W)/2
    return pp, cov, nll
grid = [0, .03, .06, .09, .12, .15, .2, .3]; C_ = []
for sn in grid:
    pp, cc, nll = fitC(sn); C_.append((sn, nll, a_of(pp), a_err(pp, cc))); print('C s_n %.2f  -lnL %.2f  a %.4f +- %.4f' % C_[-1])
best = min(C_, key=lambda x: x[1]); out['C_night_correlated'] = dict(grid=C_, ml_sn=best[0], a=best[2], a_err=best[3])

# D  jackknife and bootstrap over nights
aj = np.array(aj); nn = len(aj); out['D_jackknife'] = dict(a_err=float(np.sqrt((nn-1)/nn*((aj-aj.mean())**2).sum())), a_loo=aj.round(4).tolist())
print('D jackknife a err %.4f' % out['D_jackknife']['a_err'])
BS = []
for it in range(150):
    pick = rng.choice(NI, len(NI), replace=True); idx = np.concatenate([np.where(night == n)[0] for n in pick])
    if len(set(pick)) < 4: continue
    pj = fit(mj[idx], b[idx, 1], b[idx, 2], sg[idx])[0]; po = fit(mj[idx], b[idx, 1], b[idx, 2], sg[idx], 100.)[0]
    BS.append((a_of(pj), a_of(po)))
BS = np.array(BS); out['D_bootstrap'] = dict(n=len(BS), a_err=float(BS[:, 0].std()), ps1only_minus_joint_mean=float((BS[:, 1]-BS[:, 0]).mean()), ps1only_minus_joint_std=float((BS[:, 1]-BS[:, 0]).std()))
print('D bootstrap', out['D_bootstrap'])

# E  TESS prior width
E_ = []
for pr in (.5, 1., 3., 10., 100.):
    pp, cc, _, _ = fit(mj, b[:, 1], b[:, 2], sg, pr); E_.append((pr, a_of(pp), a_err(pp, cc))); print('E prior x%g  a %.4f +- %.4f' % E_[-1])
out['E_prior'] = E_
json.dump(out, open('work2/errors_v2.json', 'w'), indent=1, default=float)
