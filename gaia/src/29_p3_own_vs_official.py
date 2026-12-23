"""Phase 3 补：自己拟合的轨道（results/p3/own_orbits.csv）和发表值比较。比较阶段，读候选表。
用法（在 gaia/ 下）：.venv/bin/python -I src/29_p3_own_vs_official.py。输出 results/p3/own_vs_official.txt
"""
import numpy as np, pandas as pd
O = pd.read_csv('results/p3/own_orbits.csv'); c = pd.read_csv('data/bh_two_body_orbit.csv').set_index('source_id')
rows = []
for _, o in O.iterrows():
    r = c.loc[o.source_id]
    d = dict(source_id=o.source_id, 理由=o.refute_reason, 类型=o.solution_type, P自己=o.P, P官方=r.period, P差σ=(o.P - r.period) / r.period_error,
             e自己=o.e, e官方=r.eccentricity)
    if o.solution_type == 'SB1': d.update(K自己=o.K, K官方=r.semi_amplitude_primary, ω自己=o.omega, ω官方=r.arg_periastron)
    else: d.update(a0自己=o.a0, a0官方=r.semi_major_axis, i自己=o.inc, i官方=r.inclination, ω自己=o.omega, ω官方=r.arg_periastron)
    rows.append(d)
T = pd.DataFrame(rows).sort_values(['理由', 'source_id'])
T['P一致'] = np.abs(T.P差σ) < 3
txt = f'P 在 3σ 内一致：{T.P一致.sum()}/{len(T)}\n\n' + T.to_string(index=False, float_format=lambda v: f'{v:.4g}') + '\n'
open('results/p3/own_vs_official.txt', 'w').write(txt); print(txt)
