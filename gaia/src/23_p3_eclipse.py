"""Phase 3：复现“食双星”否定（5 个）。读候选表的轨道（比较阶段）。
用法（在 gaia/ 下；加 --own 则用 src/27_p3_own_orbits.py 自己拟合的轨道，输出加 _own）：.venv/bin/python -I src/23_p3_eclipse.py
做法：G 波段逐次测光（时间 = g_obs_time + 2455197.5，BJD）按发表的 P、e、近心点时刻折叠成平近点角相位；
  两次合（ν + ω = 90°、270°）的相位标出来。找“暗点”：比中位数暗 5 倍稳健散布（1.4826·MAD）以上的点，
  看它们离最近的合有多远（相位）。食双星的暗点应该集中在合附近。
  再算合前后 ±0.02 相位内点的中位星等减去其余点的中位星等。
输出：results/p3/eclipse.txt、results/figs/p3_eclipse.png
"""
import sys
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.table import Table
sys.path.insert(0, 'src/lib'); import p2
J2017_5 = 2457936.875
import os
OWN = '--own' in sys.argv; CAND = 'results/p3/own_orbits_table.csv' if OWN else 'data/bh_two_body_orbit.csv'; SUF = '_own' if OWN else ''
c = pd.read_csv(CAND); S = c[c.refute_reason == 'eclipsing']
missing = [int(s) for s in S.source_id if not os.path.exists(f'data/p3/{int(s)}/EPOCH_PHOTOMETRY.xml')]
S = S[~S.source_id.isin(missing)]
fig, axs = plt.subplots(len(S), 1, figsize=(7, 2.3 * len(S)), squeeze=False); axs = axs[:, 0]; out = [f'缺测光数据：{missing}'] if missing else []
def mphase(nu, e):   # 真近点角 → 平近点角相位 [0,1)
    E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(nu / 2), np.sqrt(1 + e) * np.cos(nu / 2)); return ((E - e * np.sin(E)) / (2 * np.pi)) % 1
for ax, (_, r) in zip(axs, S.iterrows()):
    sid = int(r.source_id); t = Table.read(f'data/p3/{sid}/EPOCH_PHOTOMETRY.xml')
    ok = np.isfinite(np.asarray(t['g_mag'], float)) & np.isfinite(np.asarray(t['g_obs_time'], float))
    jd = np.asarray(t['g_obs_time'], float)[ok] + 2455197.5; g = np.asarray(t['g_mag'], float)[ok]
    ph = ((jd - (J2017_5 + r.t_periastron)) / r.period) % 1
    w = np.radians(r.arg_periastron); conj = [mphase(np.pi / 2 - w, r.eccentricity), mphase(3 * np.pi / 2 - w, r.eccentricity)]
    d = np.min([np.abs((ph - x + 0.5) % 1 - 0.5) for x in conj], axis=0)
    med = np.median(g); sig = 1.4826 * np.median(np.abs(g - med)); faint = g > med + 5 * sig
    inw = d < 0.02; depth = np.median(g[inw]) - np.median(g[~inw]) if inw.sum() else np.nan
    out.append(f'{sid}（{r.solution_type}，P={r.period:.1f} 天，i={r.inclination:.1f}°，ω={r.arg_periastron:.0f}°）：N={len(g)}，散布 {sig * 1000:.1f} mmag；'
               f'暗点（>5σ）{faint.sum()} 个，离最近合的相位 {np.array2string(np.sort(d[faint]), precision=3)}；'
               f'合 ±0.02 内 {inw.sum()} 点，中位星等差 {depth * 1000:+.1f} mmag；最暗点比中位数暗 {(g.max() - med) * 1000:.0f} mmag')
    ax.plot(ph, g, 'k.', ms=3); [ax.axvline(x, color='r', lw=0.8) for x in conj]; ax.invert_yaxis()
    ax.set_title(f'{sid}  P={r.period:.1f} d', fontsize=8); ax.set_ylabel('G')
axs[-1].set_xlabel('mean-anomaly phase (red: conjunctions)'); fig.tight_layout(); fig.savefig(f'results/figs/p3_eclipse{SUF}.png', dpi=110)
txt = '\n'.join(out) + '\n'; open(f'results/p3/eclipse{SUF}.txt', 'w').write(txt); print(txt)
