"""Phase 1 补：加 5 次地面视向速度，重做 BH3 联合拟合（kepmodel + emcee），看能否和 Gaia Collaboration, Mazeh et al. (2026) 表 1 对上。

用法（在 gaia/ 下）：OMP_NUM_THREADS=1 nice .venv/bin/python -I src/08_bh3_fit_ground.py [地面数据文件 输出后缀]
  默认 data/bh3/ground_rv/bh3_ground_rv_v2.csv：Vanden Broeck et al. 2026 的那一点发表值没有做质心改正，这里加了改正（原值在 bh3_ground_rv.csv 和备注里；见工作文档地面视向速度一节）。
输入：results/03_bh3_*.csv（同第 05 步）+ 地面视向速度（Gaia Collaboration, Panuzzo et al. 2024 表 C.1 的 4 次，Vanden Broeck et al. 2026 的 1 次）。
视差零点放进拟合（bh3_model.load），零点系统误差按重拟合量出的响应传到 a1、视差。
两种模型：A 地面和 Gaia RVS 共用零点；B 地面数据另加一个零点差。都和 Gaia RVS 共用一个视向速度抖动项。
初值：第 04 步网格最佳点（与第 05 步相同）。不读 data/bh3/answer/。M1 = 0.81 ± 0.05（Mazeh et al. 2026 表 1）。
emcee 设置同第 05 步。输出：results/08_bh3_ground_{A,B}_posterior.csv、results/08_bh3_ground.txt、results/figs/08_bh3_ground_rv.png
"""
import sys, time, io, contextlib
import numpy as np, pandas as pd, emcee
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.sans-serif'] = ['Arial Unicode MS', 'STHeiti']
sys.path.insert(0, 'src/lib'); import bh3_model as bm

SEED, NWALK, NSTEP, BURN, THIN = 20261223, 40, 60000, 10000, 20
M1_MU, M1_SIG, PLX_SYS = 0.81, 0.05, 0.007
AU_KM, DAY_S = 1.495978707e8, 86400.0
GFILE = sys.argv[1] if len(sys.argv) > 1 else 'data/bh3/ground_rv/bh3_ground_rv_v2.csv'   # Vanden Broeck 那一点已做质心改正
SUF = sys.argv[2] if len(sys.argv) > 2 else ''
A, R = bm.load(); G = pd.read_csv(GFILE)
bias = bm.bias()   # 视差零点已在 bm.load() 里放进拟合
g = pd.read_csv('results/04_period_search.csv'); b = g.loc[g.chi2_joint_min.idxmin()]

def m2_of(f, m1):
    m2 = np.cbrt(f * (m1 + 30.0) ** 2)
    for _ in range(60):
        m2 = m2 - (m2 ** 3 - f * (m1 + m2) ** 2) / (3 * m2 ** 2 - 2 * f * (m1 + m2))
    return m2

out_txt, models = [], {}
for tag, goff in [('A', False), ('B', True)]:
    m = bm.build(A, R, G, ground_offset=goff)
    bm.add_orbit_from_grid(m, b.P, b.e_at_joint, np.radians(b.M0_deg_at_joint))
    bm.fit_two_stage(m)
    names = list(m.fit_param); x0 = m.get_param(); ix = {n: i for i, n in enumerate(names)}
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf): m.show_param()
    head = (f'=== 模型 {tag}：' + ('地面视向速度另加零点差' if goff else '地面和 Gaia RVS 共用零点') + ' ===\n'
            + f'最大似然：χ²_天体测量 = {m.astro.chi2():.1f}（52 点），χ²_视向速度 = {m.rv.chi2():.1f}（{len(R) + len(G)} 点），lnL = {m.loglike():.2f}\n' + buf.getvalue())
    def lnprob(x):
        if not (0 <= x[ix['kep.bh.e']] < 0.99 and x[ix['kep.bh.assini']] > 0 and 100 < x[ix['kep.bh.P']] < 50000
                and 0 < x[ix['kep.bh.i']] < np.pi and x[ix['astro.cov.jit.sig']] >= 0 and x[ix['rv.cov.jit.sig']] >= 0):
            return -np.inf
        try:
            ll = m.loglike(x)
        except Exception:
            return -np.inf
        return ll if np.isfinite(ll) else -np.inf
    pe = m.get_param_error(); err = np.asarray(pe[1] if isinstance(pe, tuple) else pe, float)
    err = np.where(np.isfinite(err) & (err > 0), err, np.abs(x0) * 1e-3 + 1e-6)
    rng = np.random.default_rng(SEED)
    p0 = x0 + 0.1 * err * rng.standard_normal((NWALK, len(x0)))
    for k in ['astro.cov.jit.sig', 'rv.cov.jit.sig']: p0[:, ix[k]] = np.abs(p0[:, ix[k]])
    np.random.seed(SEED); t0 = time.time()
    sam = emcee.EnsembleSampler(NWALK, len(x0), lnprob); sam.run_mcmc(p0, NSTEP, progress=False)
    tau = np.nanmax(sam.get_autocorr_time(discard=BURN, quiet=True))
    ch = sam.get_chain(discard=BURN, thin=THIN, flat=True); S = pd.DataFrame(ch, columns=names)
    def fit_at(db, goff=goff):
        A2, R2 = bm.load(db); m2_ = bm.build(A2, R2, G, ground_offset=goff); bm.add_orbit_from_grid(m2_, b.P, b.e_at_joint, np.radians(b.M0_deg_at_joint))
        with contextlib.redirect_stdout(io.StringIO()): bm.fit_two_stage(m2_)
        return m2_
    resp = bm.zp_response(fit_at, lambda mm: (mm.get_param('kep.bh.assini') / np.sin(mm.get_param('kep.bh.i')), mm.get_param('astro.lin.plx')))
    dz = PLX_SYS * rng.standard_normal(len(S))     # 零点系统误差，按响应传到 a1、视差
    P = S['kep.bh.P']; e = S['kep.bh.e']; inc = S['kep.bh.i']; asini = S['kep.bh.assini']; a_s = asini / np.sin(inc) * (1 + resp['dlna1'] * dz)
    plx_c = S['astro.lin.plx'] + resp['dplx'] * dz
    head += f'零点系统误差响应：d ln a1/d零点 = {resp["dlna1"]:+.3f}/mas，dϖ/d零点 = {resp["dplx"]:+.3f}\n'
    D = pd.DataFrame({'P_d': P, 'e': e, 'i_deg': np.degrees(inc), 'omega_deg': np.degrees(S['kep.bh.omega']) % 360,
                      'Omega_deg': np.degrees(S['kep.bh.bigomega']) % 360,
                      'Tperi_rel_d': bm.T_REF - bm.J2017_5 - (((S['kep.bh.M0'] + np.pi) % (2 * np.pi)) - np.pi) / (2 * np.pi) * P,   # 相对 J2017.5
                      'plx_mas': S['astro.lin.plx'] + bias, 'plx_corr_mas': plx_c, 'gamma_kms': S['rv.lin.offset'] / 1e3,
                      'a1_AU': a_s, 'a0_mas': a_s * plx_c,   # 光心轨道角大小（拟合里 a0 = a1·ϖ_corr），直接和官方 a0 比
                      'K1_kms': 2 * np.pi * asini * AU_KM / (P * DAY_S * np.sqrt(1 - e ** 2)),
                      'fM_Msun': a_s ** 3 / (P / 365.25) ** 2,
                      'jit_astro_mas': S['astro.cov.jit.sig'], 'jit_rv_kms': S['rv.cov.jit.sig'] / 1e3})
    if goff: D['ground_offset_kms'] = S['rv.lin.ground_offset'] / 1e3
    D['M2_Msun'] = m2_of(D.fM_Msun.values, M1_MU + M1_SIG * rng.standard_normal(len(D)))
    q = D.quantile([0.16, 0.5, 0.84]).T; q.columns = ['p16', 'median', 'p84']
    q['minus'] = q['median'] - q['p16']; q['plus'] = q['p84'] - q['median']
    q.to_csv(f'results/08_bh3_ground{SUF}_{tag}_posterior.csv', float_format='%.8g')
    out_txt.append(head + f'emcee：{len(ch)} 个样本，{time.time() - t0:.0f} 秒，接受率 {np.mean(sam.acceptance_fraction):.2f}，'
                   f'最大自相关时间 {tau:.0f} 步（有效步数/τ = {(NSTEP - BURN) / tau:.0f}）\n'
                   + q[['median', 'minus', 'plus']].to_string(float_format=lambda v: f'{v:.5g}') + '\n')
    print(out_txt[-1], flush=True)
    m.set_param(np.median(ch, axis=0)); models[tag] = m
open(f'results/08_bh3_ground{SUF}.txt', 'w').write('\n'.join(out_txt))

# 图：视向速度曲线（模型 A、B），Gaia RVS 和地面数据
fig, ax = plt.subplots(2, 1, figsize=(9, 6.5), sharex=True, gridspec_kw=dict(height_ratios=[3, 1.3]))
tt = np.linspace(2456900, 2461200, 3000)
for tag, col in [('A', 'C3'), ('B', 'C2')]:
    m = models[tag]; rvm = m.rv
    # 在密集时间上算轨道速度：用残差反推观测时刻的模型，并在密集时刻用 kepmodel 的 keplerian 计算
    kep = rvm.keplerian['bh']; v = kep.rv(tt - bm.T_REF) / 1e3 + m.get_param('rv.lin.offset') / 1e3
    ax[0].plot(tt - 2457000, v, color=col, lw=1, label=f'模型 {tag}（' + ('地面另加零点差' if tag == 'B' else '共用零点') + '）')
ax[0].errorbar(R.time_jd - 2457000, R.rv_kms, R.rv_err_kms, fmt='o', ms=3, color='C0', label='Gaia RVS（17 次）')
ax[0].errorbar(G.time_jd - 2457000, G.rv_kms, G.rv_err_kms, fmt='s', ms=4, color='k', label='地面（5 次）')
ax[0].set_ylabel('视向速度 (km/s)'); ax[0].legend(fontsize=8)
mA = models['A']; RR = pd.concat([R.assign(g=0), G.assign(g=1)]).sort_values('time_jd')
resA = mA.rv.residuals() / 1e3
ax[1].errorbar(RR.time_jd - 2457000, resA, RR.rv_err_kms, fmt='o', ms=3, color='C3'); ax[1].axhline(0, color='k', lw=.5)
ax[1].set_ylabel('残差，模型 A (km/s)'); ax[1].set_xlabel('JD − 2457000')
for a_ in ax: a_.grid(alpha=.3)
fig.tight_layout(); fig.savefig(f'results/figs/08_bh3_ground{SUF}_rv.png', dpi=130)
