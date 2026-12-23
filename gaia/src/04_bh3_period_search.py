"""Phase 1 第 1 步：BH3 的周期搜索（不用任何官方参数）。

用法（在 gaia/ 下）：OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 nice .venv/bin/python -I src/04_bh3_period_search.py
输入：results/03_bh3_astrometry.csv（52 次过境），results/03_bh3_rv.csv（17 次视向速度）。不读 data/bh3/answer/。
模型（固定 P、e、M0 后都是线性的）：
  天体测量（沿扫描）：w = sinψ·(Δα* + μα*·τ) + cosψ·(Δδ + μδ·τ) + ϖ·f + cosψ·(A·X + F·Y) + sinψ·(B·X + G·Y)
      X = cos E − e，Y = √(1−e²)·sin E（Thiele–Innes 系数 A、B、F、G，Gaia 约定：Δδ_orb = A X + F Y，Δα*_orb = B X + G Y）
  视向速度：v = γ' + c₁·cos ν + c₂·sin ν（c₁ = K cos ω，c₂ = −K sin ω，γ' = γ + K e cos ω）
  E 由 M = M0 + 2π(t − t_ref)/P 解开普勒方程，t_ref = 计时零点 JD 2457936.0（任意取的整数儒略日，不是 J2017.5 = JD 2457936.875）。
网格：P 100–20000 天对数 300 点，e 0–0.95 步长 0.05，M0 每 10°。对每个 P 取 χ²(e, M0) 的最小值。
输出：results/04_period_search.csv（每个 P 的最小 χ²），results/04_period_search_best.txt，results/figs/04_period_search.png
"""
import numpy as np, pandas as pd, time
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.sans-serif'] = ['Arial Unicode MS', 'STHeiti']
T_REF = 2457936.0   # 计时零点（不是 J2017.5）
A = pd.read_csv('results/03_bh3_astrometry.csv'); R = pd.read_csv('results/03_bh3_rv.csv')
ta = A.time_jd.values - T_REF; w = A.pos_al_mas.values; sw = A.pos_al_err_mas.values
s, c, f = np.sin(A.scan_angle_rad.values), np.cos(A.scan_angle_rad.values), A.parallax_factor_al.values
tr = R.time_jd.values - T_REF; v = R.rv_kms.values; sv = R.rv_err_kms.values

def kepler_E(M, e):
    E = M + e * np.sin(M)
    for _ in range(50):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E

def chi2_batch(Mfun, y, sig):
    """Mfun: (k, n, p) 设计矩阵；返回 k 个加权最小二乘的 χ²"""
    Mw = Mfun / sig[None, :, None]; yw = y / sig
    N = np.einsum('kni,knj->kij', Mw, Mw); b = np.einsum('kni,n->ki', Mw, yw)
    x = np.linalg.solve(N, b[..., None])[..., 0]
    r = yw[None, :] - np.einsum('kni,ki->kn', Mw, x)
    return np.sum(r ** 2, axis=1)

Ps = np.geomspace(100, 20000, 300); es = np.arange(0, 0.951, 0.05); M0s = np.radians(np.arange(0, 360, 10))
EE, MM = np.meshgrid(es, M0s, indexing='ij'); EE, MM = EE.ravel(), MM.ravel()
lin_a = np.c_[s, c, s * ta / 365.25, c * ta / 365.25, f]
rows = []; t0 = time.time()
for P in Ps:
    Ea = kepler_E(MM[:, None] + 2 * np.pi * ta[None, :] / P, EE[:, None])
    X, Y = np.cos(Ea) - EE[:, None], np.sqrt(1 - EE[:, None] ** 2) * np.sin(Ea)
    Ma = np.concatenate([np.broadcast_to(lin_a, (len(EE),) + lin_a.shape), np.stack([c * X, c * Y, s * X, s * Y], axis=2)], axis=2)
    ca = chi2_batch(Ma, w, sw)
    Er = kepler_E(MM[:, None] + 2 * np.pi * tr[None, :] / P, EE[:, None])
    nu = 2 * np.arctan2(np.sqrt(1 + EE[:, None]) * np.sin(Er / 2), np.sqrt(1 - EE[:, None]) * np.cos(Er / 2))
    Mr = np.stack([np.ones_like(nu), np.cos(nu), np.sin(nu)], axis=2)
    cr = chi2_batch(Mr, v, sv)
    k = np.argmin(ca + cr)
    rows.append(dict(P=P, chi2_astro_min=ca.min(), chi2_rv_min=cr.min(), chi2_joint_min=(ca + cr).min(),
                     e_at_joint=EE[k], M0_deg_at_joint=np.degrees(MM[k]), chi2_astro_at_joint=ca[k], chi2_rv_at_joint=cr[k]))
d = pd.DataFrame(rows); d.to_csv('results/04_period_search.csv', index=False)
b = d.loc[d.chi2_joint_min.idxmin()]
lin = chi2_batch(np.broadcast_to(lin_a, (1,) + lin_a.shape).copy(), w, sw)[0]
txt = (f'网格 {len(Ps)}×{len(es)}×{len(M0s)}，用时 {time.time() - t0:.0f} 秒\n'
       f'无轨道（五参数）天体测量 χ² = {lin:.0f}（52 点）\n'
       f'联合最小：P = {b.P:.0f} 天，e = {b.e_at_joint:.2f}，M0 = {b.M0_deg_at_joint:.0f}°，χ²_天体测量 = {b.chi2_astro_at_joint:.1f}（52 点，9 参数），χ²_视向速度 = {b.chi2_rv_at_joint:.1f}（17 点，3 参数）\n'
       f'只用天体测量的最小：P = {d.loc[d.chi2_astro_min.idxmin()].P:.0f} 天；只用视向速度的最小：P = {d.loc[d.chi2_rv_min.idxmin()].P:.0f} 天\n')
open('results/04_period_search_best.txt', 'w').write(txt); print(txt)
fig, ax = plt.subplots(3, 1, figsize=(7, 7), sharex=True)
for a_, col, lab in zip(ax, ['chi2_astro_min', 'chi2_rv_min', 'chi2_joint_min'], ['天体测量', '视向速度', '联合']):
    a_.semilogx(d.P, d[col]); a_.set_yscale('log'); a_.set_ylabel(f'{lab} 最小 χ²'); a_.grid(alpha=.3)
ax[-1].set_xlabel('周期 P (天)'); ax[0].set_title('BH3 周期搜索（对 e、M0 取最小）', fontsize=10)
for a_ in ax: a_.axvline(A.time_jd.max() - A.time_jd.min(), color='gray', ls=':', lw=1)
fig.tight_layout(); fig.savefig('results/figs/04_period_search.png', dpi=130)
