"""Phase 3：“和视向速度不符”的后备检验，只用 TAP 汇总表 all_source_rvs（data/p3/answer/all_source_rvs.csv），不需要逐次视向速度。
用法（在 gaia/ 下；加 --own 则用 src/27_p3_own_orbits.py 自己拟合的轨道，输出加 _own）：.venv/bin/python -I src/24_p3_rv_amp.py
暗伴星时可见星视向速度的峰峰值 = 2K，K = 2π a0 sin i / (ϖ_corr P √(1−e²))。RVS 观测跨度约 5.5 年，P 比它短时应该看到接近 2K 的变化。
比较 rv_amplitude_robust（RVS 稳健的最大减最小）与 2K。比值远小于 1（且 2K 远大于单次误差）→ 不相容。
汇总表里没有 rv_amplitude_robust 的源（RVS 有效测量不够）记为“无统计量”，不算相容。
对象：有天体测量解（Orbital、AstroSpectroSB1）且 RVS 有 ≥5 次有效测量的全部候选，按官方分级分组。
输出：results/p3/rv_amp.txt
"""
import sys
import numpy as np, pandas as pd
OWN = '--own' in sys.argv; CAND = 'results/p3/own_orbits_table.csv' if OWN else 'data/bh_two_body_orbit.csv'; SUF = '_own' if OWN else ''
AU_KM, DAY_S = 1.495978707e8, 86400.0
c = pd.read_csv(CAND).merge(pd.read_csv('data/p3/answer/all_source_rvs.csv'), on='source_id', how='left')
c = c[c.solution_type.isin(['Orbital', 'AstroSpectroSB1']) & (c.rv_nb_transits >= 5)].copy()
e = c.eccentricity
c['K预测'] = 2 * np.pi * c.semi_major_axis / (c.parallax - c.tentative_parallax_bias) * np.sin(np.radians(c.inclination)) * AU_KM / (c.period * DAY_S * np.sqrt(1 - e ** 2))
c['比值'] = c.rv_amplitude_robust / (2 * c.K预测)
c['组'] = np.where(c.confidence_level == 1, '可靠', np.where(c.confidence_level == 2, '不确定', '否定：' + c.refute_reason.fillna('')))
cols = ['source_id', '组', 'solution_type', 'period', 'rv_nb_transits', 'K预测', 'rv_amplitude_robust', 'rv_mean_of_errors_robust', '比值']
c['判断'] = np.where(c.比值.isna() | c.rv_mean_of_errors_robust.isna(), '无统计量',
                    np.where((c.比值 < 0.5) & (2 * c.K预测 > 5 * c.rv_mean_of_errors_robust), '不相容', '相容'))
cm = pd.crosstab(c.组, c.判断, margins=True)
txt = (f'规则：rv_amplitude_robust / 2K < 0.5 且 2K > 5 倍平均单次误差 → 不相容。\n{cm.to_string()}\n\n'
       + c.sort_values(['组', '比值'])[cols + ['判断']].to_string(index=False, float_format=lambda v: f'{v:.3g}') + '\n')
open(f'results/p3/rv_amp{SUF}.txt', 'w').write(txt); print(txt)
