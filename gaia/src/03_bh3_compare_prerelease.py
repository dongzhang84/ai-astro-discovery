"""Phase 0 第 3 步：比较 BH3 的 DR4 逐次数据和 2024 年预发布数据（Gaia Collaboration, Panuzzo et al. 2024，VizieR J/A+A/686/L2）。

用法（在 gaia/ 下）：.venv/bin/python -I src/03_bh3_compare_prerelease.py | tee results/03_prerelease_compare.txt
对应关系：预发布的 CCDID 1–9 是 AF1–AF9，对应 DR4 数组下标 1–9（下标 0 是 SM）。
"""
import numpy as np, pandas as pd
from astropy.io.votable import parse
from astropy.table import Table
v = {t.name.split('/')[-1]: t.to_table().to_pandas() for t in parse('data/bh3/prerelease_2024/vizier_J_A+A_686_L2.xml').iter_tables()}
pa, prv = v['tableb1'], v['tableb2']
a = Table.read('data/bh3/EPOCH_ASTROMETRY.xml'); rv = Table.read('data/bh3/EPOCH_PARAMETERS_RVS_SINGLE.xml').to_pandas()
ta, tp = set(np.asarray(a['transit_id'])), set(pa.TransitID)
print(f'天体测量：预发布 {len(tp)} 次过境、{len(pa)} 个 CCD 测量（outlier 标记 {int(pa.outFlag.sum())}）；DR4 {len(ta)} 次过境；'
      f'共同 {len(ta & tp)}，只在预发布 {len(tp - ta)}，只在 DR4 {len(ta - tp)}')
rows = []
for i in range(len(a)):
    p = pa[pa.TransitID == int(a['transit_id'][i])]
    tt = np.asarray(a['obs_time_tcb'][i], float); bc = float(a['obs_time_bary_corr'][i])
    pos = np.asarray(a['centroid_pos_al'][i], float); psi = np.radians(np.asarray(a['scan_pos_angle'][i], float))
    for _, q in p.iterrows():
        k = int(q.CCDID)
        if np.isfinite(pos[k]) and np.isfinite(tt[k]) and np.isfinite(bc):
            rows.append(((2455197.5 + tt[k] / 86400e9 - q.ObsTime) * 86400, bc / 1e9, pos[k] - q.CentPosal, psi[k], q.e_CentPosal))
d = pd.DataFrame(rows, columns=['dt_s', 'bc_s', 'dpos', 'psi', 'err'])
print(f'同一过境、同一 CCD 的测量 {len(d)} 对（DR4 缺时间或位置的跳过）')
M = np.c_[np.sin(d.psi), np.cos(d.psi), np.ones(len(d))]; x, *_ = np.linalg.lstsq(M, d.dpos, rcond=None); r = d.dpos - M @ x
print(f'位置 DR4 − 预发布：原始 |差| 中位数 {d.dpos.abs().median():.3f} mas；拟合参考点偏移 Δα* = {x[0]:+.3f}，Δδ = {x[1]:+.3f}，常数 {x[2]:+.3f} mas 后，'
      f'残差 |.| 中位数 {r.abs().median():.3f} mas（预发布单次误差中位数 {d.err.median():.3f} mas），最大 {r.abs().max():.2f} mas')
s, c = np.polyfit(d.bc_s, d.dt_s, 1)
print(f'时间：DR4 的 obs_time_tcb − 预发布 ObsTime = {s:+.3f} × obs_time_bary_corr {c:+.2f} 秒，拟合后残差 {np.std(d.dt_s - (s * d.bc_s + c)):.3f} 秒；'
      f'质心修正 |bc| 最大 {d.bc_s.abs().max():.0f} 秒')
m = rv.merge(prv, left_on='transit_id', right_on='TransitID')
print(f'视向速度：预发布 {len(prv)} 次，DR4 {len(rv)} 次，共同 {len(m)}；|DR4 − 预发布| 最大 {np.max(np.abs(m.radial_velocity - m.RV)):.2f} km/s，'
      f'时间差最大 {np.max(np.abs(m.obs_time_rv + 2455197.5 - m.ObsTime)) * 86400:.0f} 秒')
