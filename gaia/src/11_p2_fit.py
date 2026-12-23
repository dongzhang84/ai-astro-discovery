"""Phase 2 第 2–4 步：对一个源做整理输入、周期搜索、kepmodel 拟合、emcee 后验、推导量（src/lib/p2.py）。不读 answer/。

用法（在 gaia/ 下）：OMP_NUM_THREADS=1 nice -n 19 .venv/bin/python -I src/11_p2_fit.py 名字 [--zp]
  --zp：视差零点放进拟合（p2.zp_correct），输出文件名加 _zp。只对有视向速度的源有区别；有视向速度时另做两次重拟合，把零点系统误差传到 a1。
  --rederive：不重新采样，读 data/large/ 里已有的链，只重算推导量。
  --ground 文件：加地面视向速度（与 RVS 共用零点和抖动，同 src/08 的模型 A），输出文件名再加 _ground。
  BH3：data/p2/BH3 是指向 data/bh3 的链接。
  --long：emcee 加长到 20 万步（弃 4 万，稀释 50），用于不收敛的源（BH6），输出文件名加 _long。
M1：data/bh_two_body_orbit.csv 的 m1（Mazeh et al. 2026 的恒星模型结果），误差取 (m1_upper − m1_lower)/2。
输出：results/p2/<名字>_{inputs.txt,period_search.csv,fit.txt,posterior.csv}、results/figs/p2_<名字>.png、data/large/p2_<名字>_chain.csv.gz
"""
import sys, io, contextlib, time
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.sans-serif'] = ['Arial Unicode MS', 'STHeiti']
sys.path.insert(0, 'src/lib'); import p2

name = sys.argv[1]; ZP = '--zp' in sys.argv; SUF = '_zp' if ZP else ''; t_all = time.time()
info = p2.inputs(name); A, R = p2.load(name)
bias = float(pd.read_csv(f'data/p2/{name}/gaia_source.csv').tentative_parallax_bias.iloc[0])
A_raw = A
if ZP: A = p2.zp_correct(A, bias); info += f'；零点 {bias:+.4f} mas 放进拟合'
if '--ground' in sys.argv:
    G = pd.read_csv(sys.argv[sys.argv.index('--ground') + 1]); SUF += '_ground'
    R = pd.concat([R, G[['time_jd', 'rv_kms', 'rv_err_kms']]], ignore_index=True).sort_values('time_jd', ignore_index=True)
    info += f'；加 {len(G)} 次地面视向速度（{sys.argv[sys.argv.index("--ground") + 1]}）'
open(f'results/p2/{name}{SUF}_inputs.txt', 'w').write(info + '\n'); print(info, flush=True)

t0 = time.time(); d, lin = p2.period_search(A, R); d.to_csv(f'results/p2/{name}{SUF}_period_search.csv', index=False)
b = d.loc[d.chi2_joint_min.idxmin()]
ps = (f'周期搜索（{time.time() - t0:.0f} 秒）：无轨道 χ² = {lin:.0f}；最佳 P = {b.P:.1f} 天，e = {b.e_at_joint:.2f}，M0 = {b.M0_deg_at_joint:.0f}°，'
      f'χ² = {b.chi2_joint_min:.1f}（{len(A)} 次过境' + (f' + {len(R)} 次视向速度）' if R is not None else '）'))
# 次佳的独立周期（与最佳相差 20% 以上）
far = d[(d.P < b.P / 1.2) | (d.P > b.P * 1.2)]; b2 = far.loc[far.chi2_joint_min.idxmin()]
ps += f'；离最佳 20% 以外的次佳 P = {b2.P:.1f} 天，χ² = {b2.chi2_joint_min:.1f}'
print(ps, flush=True)

with contextlib.redirect_stdout(io.StringIO()):
    m = p2.build_and_fit(A, R, b.P, b.e_at_joint, np.radians(b.M0_deg_at_joint))
buf = io.StringIO()
with contextlib.redirect_stdout(buf): m.show_param()
chi2a = m.astro.chi2() if R is not None else m.chi2()
fit_txt = f'最大似然：χ²_天体测量 = {chi2a:.1f}（{len(A)} 点）' + (f'，χ²_视向速度 = {m.rv.chi2():.1f}（{len(R)} 点）' if R is not None else '') + '\n' + buf.getvalue()
LONG = '--long' in sys.argv
if LONG: SUF += '_long'
resp = None
if ZP and R is not None:   # 零点系统误差：零点上下各移 0.007 mas 重做最佳拟合，量 a1、视差的响应，后面按响应传到每个样本
    def a1p(mm): return mm.get_param('kep.c.assini') / np.sin(mm.get_param('kep.c.i')), mm.get_param('astro.lin.plx')
    with contextlib.redirect_stdout(io.StringIO()):
        (ap, pp), (am, pm) = [a1p(p2.build_and_fit(p2.zp_correct(A_raw, bias + sg * p2.PLX_SYS), R, b.P, b.e_at_joint, np.radians(b.M0_deg_at_joint))) for sg in (+1, -1)]
    a10, _ = a1p(m); resp = dict(dlna1=(ap - am) / (2 * p2.PLX_SYS) / a10, dplx=(pp - pm) / (2 * p2.PLX_SYS))
    fit_txt += f'零点系统误差响应：d ln a1/d零点 = {resp["dlna1"]:+.3f}/mas，dϖ/d零点 = {resp["dplx"]:+.3f}\n'
if '--rederive' in sys.argv:   # 不重新采样：读已有的链，只重算推导量
    old = pd.read_csv(f'data/large/p2_{name}{SUF}_chain.csv.gz'); S = old[list(m.fit_param)].copy()
    import re   # 采样诊断沿用上次的报告
    mm_ = re.search(r'emcee：(\d+) 个样本，(\d+) 秒，接受率 ([\d.]+)，最大自相关时间 (\d+) 步（有效步数/τ = (\d+)）', open(f'results/p2/{name}{SUF}_fit.txt').read())
    diag = dict(n=int(mm_[1]), sec=float(mm_[2]), acc=float(mm_[3]), tau=float(mm_[4]), neff_over_tau=float(mm_[5]))
else:
    S, diag = p2.posterior(m, nstep=200000, burn=40000, thin=50) if LONG else p2.posterior(m)
cand = pd.read_csv('data/bh_two_body_orbit.csv'); row = cand[cand.gaia_black_hole_name == f'Gaia-{name}'].iloc[0]
m1, m1s = row.m1, (row.m1_upper - row.m1_lower) / 2
D = p2.derived(S, bias, m1, m1s, R is not None, zp_in_fit=ZP, zp_resp=resp)
q = D.quantile([0.16, 0.5, 0.84]).T; q.columns = ['p16', 'median', 'p84']; q['minus'] = q['median'] - q.p16; q['plus'] = q.p84 - q['median']
q.to_csv(f'results/p2/{name}{SUF}_posterior.csv', float_format='%.8g')
S.join(D, rsuffix='_d').to_csv(f'data/large/p2_{name}{SUF}_chain.csv.gz', index=False)
txt = (info + '\n' + ps + '\n' + fit_txt
       + f'emcee：{diag["n"]} 个样本，{diag["sec"]:.0f} 秒，接受率 {diag["acc"]:.2f}，最大自相关时间 {diag["tau"]:.0f} 步（有效步数/τ = {diag["neff_over_tau"]:.0f}）\n'
       + f'M1 = {m1:.3f} ± {m1s:.3f}（候选表），视差零点 bias = {bias:+.4f} mas\n'
       + q[['median', 'minus', 'plus']].to_string(float_format=lambda v: f'{v:.5g}') + f'\n总用时 {time.time() - t_all:.0f} 秒\n')
open(f'results/p2/{name}{SUF}_fit.txt', 'w').write(txt); print(txt, flush=True)

fig, ax = plt.subplots(1, 2 if R is not None else 1, figsize=(11 if R is not None else 6, 3.6), squeeze=False); ax = ax[0]
ax[0].semilogx(d.P, d.chi2_joint_min); ax[0].set_yscale('log'); ax[0].axvline(A.time_jd.max() - A.time_jd.min(), color='gray', ls=':')
ax[0].set_xlabel('P (天)'); ax[0].set_ylabel('最小 χ²'); ax[0].set_title(f'{name} 周期搜索', fontsize=10)
if R is not None:
    res = m.rv.residuals() / 1e3 if False else None
    ax[1].errorbar(R.time_jd - 2457000, R.rv_kms, R.rv_err_kms, fmt='o', ms=3); ax[1].set_xlabel('JD − 2457000'); ax[1].set_ylabel('RVS (km/s)')
for a_ in ax: a_.grid(alpha=.3)
fig.tight_layout(); fig.savefig(f'results/figs/p2_{name}{SUF}.png', dpi=110)
