"""Phase 3：用候选表的数值检查 Gaia Collaboration, Mazeh et al. (2026) 第 2.1–2.3 节“可靠 / 不确定”的判定规则能否复现官方分级。只读候选表（比较阶段）。

用法（在 gaia/ 下）：.venv/bin/python -I src/17_p3_rules.py
规则（按论文文字）：
  缺 M1 → 不确定；M2,min ≤ 2·M1 → 不确定（伴星可能是发光恒星）；AstroSpectroSB1 且 f_M,a < 3 → 不确定；M2 < 3 → 不确定（可能是中子星）。
  M2,min 取候选表 m2_lower。SB1 解没有天体测量，不参与 f_M,a 规则。
输出：results/p3/rules.txt
"""
import numpy as np, pandas as pd
c = pd.read_csv('data/bh_two_body_orbit.csv'); c = c[c.confidence_level.isin([1, 2])].copy()
def rule(r):
    why = []
    if pd.isna(r.m1): why.append('缺 M1')
    else:
        if pd.notna(r.m2_lower) and r.m2_lower <= 2 * r.m1: why.append('M2min≤2M1')
        if pd.isna(r.m2_lower) and pd.isna(r.m2): why.append('缺 M2')
    if r.solution_type == 'AstroSpectroSB1' and pd.notna(r.mass_function_astro) and r.mass_function_astro < 3: why.append('fMa<3')
    if pd.notna(r.m2) and r.m2 < 3: why.append('M2<3')
    return '；'.join(why)
c['规则理由'] = c.apply(rule, axis=1); c['规则'] = np.where(c.规则理由 == '', '可靠', '不确定')
c['官方'] = c.confidence_level.map({1: '可靠', 2: '不确定'})
cm = pd.crosstab(c.官方, c.规则, margins=True)
bad = c[c.官方 != c.规则][['source_id', 'gaia_black_hole_name', 'solution_type', 'm1', 'm2', 'm2_lower', 'mass_function_astro', 'special_solution_flag', '官方', '规则', '规则理由']]
txt = f'混淆矩阵（行：官方，列：按规则）：\n{cm.to_string()}\n\n规则理由分布（官方不确定的）：\n{c[c.官方 == "不确定"].规则理由.value_counts().to_string()}\n\n不一致的：\n{bad.to_string(index=False)}\n'
open('results/p3/rules.txt', 'w').write(txt); print(txt)
