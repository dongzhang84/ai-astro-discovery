"""Phase 1 第 2、3、4 步：BH3 的天体测量 + 视向速度联合拟合（kepmodel），emcee 后验采样，推导量。

用法（在 gaia/ 下）：OMP_NUM_THREADS=1 nice .venv/bin/python -I src/05_bh3_fit.py
输入：results/03_bh3_*.csv（题目），results/04_period_search.csv 的最佳点作初值；data/bh3/gaia_source.csv 只取 tentative_parallax_bias（视差零点校准量）。
不读 data/bh3/answer/。可见星质量 M1 不能由轨道给出，取 Gaia Collaboration, Mazeh et al. (2026) 表 1 的 0.81 ± 0.05（恒星模型的结果）。
输出：results/05_bh3_fit_ml.txt（最大似然解）、results/05_bh3_posterior.csv（后验中位数和 16/84 分位）、
      data/large/05_bh3_chain.npz（稀释后的样本，不进 git）、results/figs/05_bh3_fit.png、results/figs/05_bh3_corner.png
"""
import sys, time, io, contextlib
import numpy as np, pandas as pd, emcee, corner
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.sans-serif'] = ['Arial Unicode MS', 'STHeiti']
sys.path.insert(0, 'src/lib'); import bh3_model as bm

SEED, NWALK, NSTEP, BURN, THIN = 20261223, 40, 60000, 10000, 20   # 2 万步时 有效步数/τ = 46，加长到 6 万步
M1_MU, M1_SIG = 0.81, 0.05          # Gaia Collaboration, Mazeh et al. (2026) 表 1
PLX_SYS = 0.007                      # mas，零点修正的不确定度，同 Mazeh et al. (2026) 2.1 节
AU_KM, DAY_S = 1.495978707e8, 86400.0

A, R = bm.load()
bias = float(pd.read_csv('data/bh3/gaia_source.csv').tentative_parallax_bias.iloc[0])
g = pd.read_csv('results/04_period_search.csv'); b = g.loc[g.chi2_joint_min.idxmin()]
m = bm.build(A, R); init = bm.add_orbit_from_grid(m, b.P, b.e_at_joint, np.radians(b.M0_deg_at_joint))
st1 = bm.fit_two_stage(m)
names = list(m.fit_param); x0 = m.get_param()
buf = io.StringIO()
with contextlib.redirect_stdout(buf): m.show_param()
ml_txt = (f'初值（网格最佳 P={b.P:.0f} 天，e={b.e_at_joint:.2f}，M0={b.M0_deg_at_joint:.0f}°；其余由 kepmodel 线性方法）：'
          + ', '.join(f'{k}={v:.4g}' for k, v in init.items()) + '\n'
          + f'阶段 1（抖动固定为 0）：χ²_天体测量 = {st1["chi2_astro"]:.1f}，χ²_视向速度 = {st1["chi2_rv"]:.1f}\n'
          + f'阶段 2（放开抖动）：χ²_天体测量 = {m.astro.chi2():.1f}（52 点），χ²_视向速度 = {m.rv.chi2():.1f}（17 点），lnL = {m.loglike():.2f}\n'
          + buf.getvalue())
open('results/05_bh3_fit_ml.txt', 'w').write(ml_txt); print(ml_txt)

ix = {n: i for i, n in enumerate(names)}
def lnprob(x):
    if not (0 <= x[ix['kep.bh.e']] < 0.99 and x[ix['kep.bh.assini']] > 0 and 100 < x[ix['kep.bh.P']] < 50000
            and 0 < x[ix['kep.bh.i']] < np.pi and x[ix['astro.cov.jit.sig']] >= 0 and x[ix['rv.cov.jit.sig']] >= 0):
        return -np.inf
    try:
        ll = m.loglike(x)
    except Exception:
        return -np.inf
    return ll if np.isfinite(ll) else -np.inf

rng = np.random.default_rng(SEED)
pe = m.get_param_error(); err = np.asarray(pe[1] if isinstance(pe, tuple) else pe, float)
err = np.where(np.isfinite(err) & (err > 0), err, np.abs(x0) * 1e-3 + 1e-6)
p0 = x0 + 0.1 * err * rng.standard_normal((NWALK, len(x0)))
p0[:, ix['astro.cov.jit.sig']] = np.abs(p0[:, ix['astro.cov.jit.sig']]); p0[:, ix['rv.cov.jit.sig']] = np.abs(p0[:, ix['rv.cov.jit.sig']])
t0 = time.time()
np.random.seed(SEED)   # emcee 3.1 用全局随机数
sam = emcee.EnsembleSampler(NWALK, len(x0), lnprob)
sam.run_mcmc(p0, NSTEP, progress=False)
tau = sam.get_autocorr_time(discard=BURN, quiet=True)
ch = sam.get_chain(discard=BURN, thin=THIN, flat=True)
mcmc_txt = (f'emcee：{NWALK} walkers × {NSTEP} 步，弃 {BURN}，稀释 {THIN}，{len(ch)} 个样本，用时 {time.time() - t0:.0f} 秒；'
            f'接受率 {np.mean(sam.acceptance_fraction):.2f}；自相关时间最大 {np.nanmax(tau):.0f} 步（有效步数 / τ = {(NSTEP - BURN) / np.nanmax(tau):.0f}）\n')
print(mcmc_txt)

S = pd.DataFrame(ch, columns=names)
P = S['kep.bh.P']; e = S['kep.bh.e']; inc = S['kep.bh.i']; asini = S['kep.bh.assini']
a_s = asini / np.sin(inc)                                          # 可见星绕质心的轨道半长轴（AU）
plx_c = S['astro.lin.plx'] - bias + PLX_SYS * rng.standard_normal(len(S))
D = pd.DataFrame({'P_d': P, 'e': e, 'i_deg': np.degrees(inc), 'omega_deg': np.degrees(S['kep.bh.omega']) % 360,
                  'Omega_deg': np.degrees(S['kep.bh.bigomega']) % 360,
                  'Tperi_jd': bm.T_REF - (((S['kep.bh.M0'] + np.pi) % (2 * np.pi)) - np.pi) / (2 * np.pi) * P,   # 离 J2017.5 最近的一次近心点
                  'plx_mas': S['astro.lin.plx'], 'plx_corr_mas': plx_c, 'dist_kpc': 1 / plx_c,
                  'pmra_masyr': S['astro.lin.pmra'], 'pmdec_masyr': S['astro.lin.pmdec'],
                  'gamma_kms': S['rv.lin.offset'] / 1e3, 'a1_AU': a_s, 'a0_mas': a_s * plx_c,
                  'K1_kms': 2 * np.pi * asini * AU_KM / (P * DAY_S * np.sqrt(1 - e ** 2)),
                  'fM_Msun': a_s ** 3 / (P / 365.25) ** 2,
                  'jit_astro_mas': S['astro.cov.jit.sig'], 'jit_rv_kms': S['rv.cov.jit.sig'] / 1e3})
M1 = M1_MU + M1_SIG * rng.standard_normal(len(D))
def m2_of(f, m1):  # 解 M2³ = f (M1 + M2)²（牛顿迭代）
    m2 = np.cbrt(f * (m1 + 30.0) ** 2)
    for _ in range(60):
        g_ = m2 ** 3 - f * (m1 + m2) ** 2; dg = 3 * m2 ** 2 - 2 * f * (m1 + m2); m2 = m2 - g_ / dg
    return m2
D['M1_Msun'] = M1; D['M2_Msun'] = m2_of(D.fM_Msun.values, M1)
D['M2_at_M1_0.81'] = m2_of(D.fM_Msun.values, 0.81)
slope = np.median((m2_of(D.fM_Msun.values, 0.86) - m2_of(D.fM_Msun.values, 0.76)) / 0.10)
q = D.quantile([0.16, 0.5, 0.84]).T; q.columns = ['p16', 'median', 'p84']
q['minus'] = q['median'] - q['p16']; q['plus'] = q['p84'] - q['median']
q.to_csv('results/05_bh3_posterior.csv', float_format='%.8g')
np.savez_compressed('data/large/05_bh3_chain.npz', names=np.array(names), chain=ch, derived=D.values.astype(float), derived_names=np.array(D.columns, dtype=str))
summ = mcmc_txt + f'视差零点修正：tentative_parallax_bias = {bias:+.4f} mas（gaia_source），改正视差 = 视差 − bias，另加 {PLX_SYS * 1e3:.0f} μas 高斯不确定度\n' \
       + f'M2 对 M1 的斜率 dM2/dM1 ≈ {slope:.2f}（M1 = 0.76–0.86）\n' + q[['median', 'minus', 'plus']].to_string(float_format=lambda v: f'{v:.5g}') + '\n'
open('results/05_bh3_posterior.txt', 'w').write(summ); print(summ)

# 图：视向速度、天体测量轨道信号、残差
xb = q['median']
mm = m; mm.set_param(np.median(ch, axis=0))
fig, ax = plt.subplots(2, 2, figsize=(11, 7))
tt = np.linspace(A.time_jd.min() - 300, A.time_jd.max() + 300, 2000)
rv_res = mm.rv.residuals(); rv_model = R.rv_kms.values - rv_res / 1e3
ax[0, 0].errorbar(R.time_jd - 2457000, R.rv_kms, R.rv_err_kms, fmt='o', ms=3, label='Gaia RVS')
order = np.argsort(R.time_jd.values); ax[0, 0].plot(R.time_jd.values[order] - 2457000, rv_model[order], 'r-', lw=1, label='模型（在观测时刻）')
ax[0, 0].set_xlabel('JD − 2457000'); ax[0, 0].set_ylabel('视向速度 (km/s)'); ax[0, 0].legend(fontsize=8)
ax[1, 0].errorbar(R.time_jd - 2457000, rv_res / 1e3, R.rv_err_kms, fmt='o', ms=3); ax[1, 0].axhline(0, color='k', lw=.5)
ax[1, 0].set_xlabel('JD − 2457000'); ax[1, 0].set_ylabel('视向速度残差 (km/s)')
kep_s = mm.astro.keplerian_model(); a_res = mm.astro.residuals()
ax[0, 1].errorbar(A.time_jd - 2457000, kep_s + a_res, A.pos_al_err_mas, fmt='o', ms=3, label='数据 − 五参数部分')
ax[0, 1].plot(A.time_jd - 2457000, kep_s, 'r.', ms=4, label='轨道模型（沿扫描投影）')
ax[0, 1].set_xlabel('JD − 2457000'); ax[0, 1].set_ylabel('沿扫描轨道信号 (mas)'); ax[0, 1].legend(fontsize=8)
ax[1, 1].errorbar(A.time_jd - 2457000, a_res, A.pos_al_err_mas, fmt='o', ms=3); ax[1, 1].axhline(0, color='k', lw=.5)
ax[1, 1].set_xlabel('JD − 2457000'); ax[1, 1].set_ylabel('天体测量残差 (mas)')
for a_ in ax.ravel(): a_.grid(alpha=.3)
fig.suptitle('BH3 联合拟合（后验中位数）', fontsize=11); fig.tight_layout(); fig.savefig('results/figs/05_bh3_fit.png', dpi=130)
cols = ['P_d', 'e', 'i_deg', 'a0_mas', 'K1_kms', 'plx_corr_mas', 'M2_Msun']
fig = corner.corner(D[cols].values, labels=['P (d)', 'e', 'i (°)', 'a0 (mas)', 'K1 (km/s)', 'ϖ_corr (mas)', 'M2 (M☉)'],
                    quantiles=[0.16, 0.5, 0.84], show_titles=True, title_fmt='.3g', title_kwargs={'fontsize': 8})
fig.savefig('results/figs/05_bh3_corner.png', dpi=100)
