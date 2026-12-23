"""Phase 3：复现“扫描角信号过大”否定。Gaia Collaboration, Mazeh et al. (2026)：spurious_signal 表里 astro_scanangle_ampl35_over_error > 5 且 P < 1 年 → 不可靠。
读候选表和 data/p3/answer/spurious_signal.csv（20 行 ADQL 查询，126 个候选全部）。
用法（在 gaia/ 下；加 --own 则用 src/27_p3_own_orbits.py 自己拟合的轨道，输出加 _own）：.venv/bin/python -I src/20_p3_scanangle.py
输出：results/p3/scanangle.txt
"""
import sys
import pandas as pd
OWN = '--own' in sys.argv; CAND = 'results/p3/own_orbits_table.csv' if OWN else 'data/bh_two_body_orbit.csv'; SUF = '_own' if OWN else ''
c = pd.read_csv(CAND); s = pd.read_csv('data/p3/answer/spurious_signal.csv')
T = c.merge(s, on='source_id', how='left')
T = T[T.solution_type.isin(['Orbital', 'AstroSpectroSB1', 'OrbitalTargetedSearch'])].copy()
T['规则'] = (T.astro_scanangle_ampl35_over_error > 5) & (T.period < 365.25)
T['官方'] = T.refute_reason == 'too large scan angle signal'
cm = pd.crosstab(T.官方, T.规则, margins=True)
show = T[T.规则 | T.官方 | (T.astro_scanangle_ampl35_over_error > 5)][['source_id', 'solution_type', 'period', 'astro_scanangle_ampl35_over_error', 'confidence_level', 'refute_reason', '官方', '规则']]
txt = (f'有天体测量解的候选 {len(T)} 个，spurious_signal 有值 {T.astro_scanangle_ampl35_over_error.notna().sum()} 个\n'
       f'混淆矩阵（行：官方以“扫描角信号过大”否定，列：规则 ampl35/err>5 且 P<1 年）：\n{cm.to_string()}\n\n'
       f'规则或官方为真、或 ampl35/err>5 的源：\n{show.sort_values("astro_scanangle_ampl35_over_error", ascending=False).to_string(index=False)}\n')
open(f'results/p3/scanangle{SUF}.txt', 'w').write(txt); print(txt)
