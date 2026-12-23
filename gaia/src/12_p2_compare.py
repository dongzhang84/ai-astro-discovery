"""Phase 2 第 5 步：各源的结果与官方结果比较。Phase 2 只有这个脚本读 data/p2/<名字>/answer/。

用法（在 gaia/ 下）：.venv/bin/python -I src/12_p2_compare.py
比较对象：
  1. DR4 nss_two_body_orbit 中与我们所用数据相同类型的解（answer/nss_two_body_orbit.csv；类型从 results/p2/<名字>_inputs.txt 的“用解”读）
  2. 候选表 data/bh_two_body_orbit.csv（= Gaia Collaboration, Mazeh et al. 2026 表 1；BH1、BH2 等 special_solution_flag 为真的是加了地面视向速度的改进解）
差别 = (我们 − 官方)/sqrt(σ我们² + σ官方²)；我们的 σ 取 16–84% 分位宽度的一半。和 NSS 解比时两边是同一份数据，误差不独立，这个 σ 只描述一致程度，不是独立检验。
输出：results/p2/compare.csv、results/p2/compare.txt
"""
import re, os
import numpy as np, pandas as pd

NAMES = ['BH3', 'BH1', 'BH2', 'BH12', 'BH26', 'BH22', 'BH6']
VERS = ['', '_zp', '_zp_ground', '_long']   # 零点在拟合外（只对有视向速度的源和零点放进拟合不同）、零点放进拟合、再加地面视向速度、加长链
cand = pd.read_csv('data/bh_two_body_orbit.csv')
rows = []
for name, ver in [(n, v) for n in NAMES for v in VERS]:
    if not os.path.exists(f'results/p2/{name}{ver}_posterior.csv'): continue
    q = pd.read_csv(f'results/p2/{name}{ver}_posterior.csv', index_col=0)
    ours = lambda k: (q.loc[k, 'median'], (q.loc[k, 'p84'] - q.loc[k, 'p16']) / 2) if k in q.index else (np.nan, np.nan)
    inp = f'results/p2/{name}{ver}_inputs.txt' if os.path.exists(f'results/p2/{name}{ver}_inputs.txt') else f'results/p2/{name}_inputs.txt'   # --long 只改采样
    typ = re.search(r'用解 (\w+)', open(inp).read()).group(1)
    def add(ref, lab, k, v, ve):
        m, s = ours(k); rows.append(dict(源=name, 版本=ver or '零点在拟合外', 对比=ref, 量=lab, 我们=m, 我们误差=s, 官方=v, 官方误差=ve,
                                        差_sigma=(m - v) / np.hypot(s, ve) if np.isfinite(ve) and ve > 0 else np.nan))
    nf = f'data/p2/{name}/answer/nss_two_body_orbit.csv'
    if os.path.exists(nf):
        N = pd.read_csv(nf); N = N[N.solution_type == typ]
        if len(N):
            n = N.iloc[0]; ref = f'NSS {typ}'
            for lab, k, c in [('P', 'P_d', 'period'), ('e', 'e', 'eccentricity'), ('i', 'i_deg', 'inclination'),
                              ('ω', 'omega_deg', 'arg_periastron'), ('Ω', 'Omega_deg', 'pos_ascending_node'),
                              ('ϖ', 'plx_mas', 'parallax'), ('μα*', 'pmra_masyr', 'pmra'), ('μδ', 'pmdec_masyr', 'pmdec'),
                              ('a0（光心轨道角大小）', 'a0_uncorr_mas', 'semi_major_axis'), ('K1', 'K1_kms', 'semi_amplitude_primary'),
                              ('γ', 'gamma_kms', 'center_of_mass_velocity')]:
                if pd.notna(n.get(c)): add(ref, lab, k, n[c], n[c + '_error'])
        else:
            rows.append(dict(源=name, 版本=ver or '零点在拟合外', 对比=f'NSS {typ}', 量='（档案里没有这种解）'))
    else:
        rows.append(dict(源=name, 版本=ver or '零点在拟合外', 对比='NSS', 量='（答案文件未下载）'))
    c = cand[cand.gaia_black_hole_name == f'Gaia-{name}'].iloc[0]
    ref = '表 1' + ('（改进解）' if c.special_solution_flag else '')
    for lab, k, col in [('P', 'P_d', 'period'), ('e', 'e', 'eccentricity'), ('a0（光心轨道角大小）', 'a0_uncorr_mas', 'semi_major_axis')]:
        add(ref, lab, k, c[col], c[col + '_error'])
    add(ref, 'f_M（官方天体测量质量函数）', 'fM_Msun', c.mass_function_astro, (c.mass_function_astro_upper - c.mass_function_astro_lower) / 2)
    add(ref, 'M2', 'M2_Msun', c.m2, (c.m2_upper - c.m2_lower) / 2)
T = pd.DataFrame(rows); T.to_csv('results/p2/compare.csv', index=False, float_format='%.6g')
txt = T.to_string(index=False, float_format=lambda v: f'{v:.5g}', na_rep='')
summ = T.dropna(subset=['差_sigma']).groupby(['源', '版本', '对比'], sort=False).差_sigma.agg(lambda x: np.max(np.abs(x))).rename('最大|差|σ').to_string()
open('results/p2/compare.txt', 'w').write(txt + '\n\n' + summ + '\n'); print(txt); print(summ)
