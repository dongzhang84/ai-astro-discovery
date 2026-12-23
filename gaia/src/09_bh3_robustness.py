"""Phase 1 补：BH3 只用 Gaia 数据时结果对处理方式的敏感程度（最大似然拟合，误差取 kepmodel 的线性化误差）。

用法（在 gaia/ 下）：OMP_NUM_THREADS=1 nice .venv/bin/python -I src/09_bh3_robustness.py
各情况都从第 04 步网格最佳点出发，同第 05 步。不读 data/bh3/answer/。
  基准：52 次过境（官方标记），17 次 RVS，两个抖动项
  1. 43 次过境（nsstools 当前过滤），其余同基准
  2. 不加抖动项
  3. 只用天体测量：第 04 步网格的周期（不另拟合）
  4. 天体测量误差放大 1.5 倍，不加抖动
M2 对 M1 的依赖另列：M1 = 0.6–1.0。输出：results/09_bh3_robustness.txt
"""
import sys, io, contextlib
import numpy as np, pandas as pd
sys.path.insert(0, 'src/lib'); import bh3_model as bm

A, R = bm.load()
g = pd.read_csv('results/04_period_search.csv'); b = g.loc[g.chi2_joint_min.idxmin()]
P0, e0, M00 = b.P, b.e_at_joint, np.radians(b.M0_deg_at_joint)
AU_KM, DAY_S = 1.495978707e8, 86400.0

def summarize(m, label, rv=True):
    p = dict(zip(m.fit_param, m.get_param())); pe = m.get_param_error(); err = dict(zip(m.fit_param, pe[1] if isinstance(pe, tuple) else pe))
    P, e, i, asini = p['kep.bh.P'], p['kep.bh.e'], p['kep.bh.i'], p['kep.bh.assini']
    a1 = asini / np.sin(i); fM = a1 ** 3 / (P / 365.25) ** 2
    m2 = 30.0
    for _ in range(60): m2 -= (m2 ** 3 - fM * (0.81 + m2) ** 2) / (3 * m2 ** 2 - 2 * fM * (0.81 + m2))
    return dict(情况=label, P=P, P_err=err['kep.bh.P'], e=e, e_err=err['kep.bh.e'], i_deg=np.degrees(i), plx=p['astro.lin.plx'],
                a1_AU=a1, M2=m2 if rv else np.nan, chi2_astro=m.astro.chi2() if hasattr(m, 'astro') else m.chi2())

rows = []
def run(label, Adata, jitter=True, errscale=1.0):
    A2 = Adata.copy(); A2['pos_al_err_mas'] *= errscale
    m = bm.build(A2, R); bm.add_orbit_from_grid(m, P0, e0, M00)
    if jitter: bm.fit_two_stage(m)
    else: m.fit()
    rows.append(summarize(m, label))

run('基准：52 次过境 + 17 RVS，带抖动', A)
A43 = pd.read_csv('results/03_bh3_astrometry_current_filters.csv').sort_values('time_jd', ignore_index=True)
A43['pos_al_mas'] = A43.pos_al_mas - bm.bias() * A43.parallax_factor_al   # 视差零点放进拟合，同 bm.load()
run('1. 43 次过境（当前过滤）', A43)
run('2. 不加抖动', A, jitter=False)
run('4. 天体测量误差 ×1.5，不加抖动', A, jitter=False, errscale=1.5)

# 3. 只用天体测量：取第 04 步网格里天体测量 χ² 最小的周期（网格分辨率有限，只看周期）
ga = g.loc[g.chi2_astro_min.idxmin()]
rows.append(dict(情况='3. 只用天体测量（第 04 步网格）', P=ga.P, P_err=np.nan, e=np.nan, e_err=np.nan,
                 i_deg=np.nan, plx=np.nan, a1_AU=np.nan, M2=np.nan, chi2_astro=ga.chi2_astro_min))
T = pd.DataFrame(rows)
# M2 随 M1
base = rows[0]; fM = base['a1_AU'] ** 3 / (base['P'] / 365.25) ** 2
lines = []
for M1 in [0.6, 0.7, 0.76, 0.81, 0.86, 0.9, 1.0]:
    m2 = 30.0
    for _ in range(60): m2 -= (m2 ** 3 - fM * (M1 + m2) ** 2) / (3 * m2 ** 2 - 2 * fM * (M1 + m2))
    lines.append(f'  M1 = {M1:.2f} → M2 = {m2:.2f}')
txt = T.to_string(index=False, float_format=lambda v: f'{v:.5g}') + f'\n\n基准解的质量函数 f_M = {fM:.3f} Msun；M2 随 M1：\n' + '\n'.join(lines) + '\n'
open('results/09_bh3_robustness.txt', 'w').write(txt); print(txt)
