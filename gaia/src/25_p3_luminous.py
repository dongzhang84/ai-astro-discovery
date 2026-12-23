"""Phase 3：复现“伴星发光”否定（2170359438392059776，SB1，P≈49.2 天）。读候选表的 SB1 轨道（比较阶段）。
用法（在 gaia/ 下；加 --own 则用 src/27_p3_own_orbits.py 自己拟合的轨道，输出加 _own）：.venv/bin/python -I src/25_p3_luminous.py
做法：逐次天体测量（nsstools 默认过滤、按过境分箱）；固定 SB1 的 P、e、近心点时刻，线性拟合 5 个天体测量参数 + Thiele–Innes 常数。
  由 Thiele–Innes 求光心轨道 a0 和倾角：p = √((A+G)²+(B−F)²) = a0(1+cos i)，q = √((A−G)²+(B+F)²) = a0(1−cos i)。
  暗伴星：光心轨道 = 可见星轨道，a0/ϖ_corr 应等于 a1 = K P √(1−e²) / (2π sin i)。比值 (a0/ϖ_corr)/a1 < 1 说明伴星发光（光心被拉向质心）。
  误差：Thiele–Innes 协方差抽 4000 次。输出 results/p3/luminous.txt
"""
import sys
import numpy as np, pandas as pd
from astropy.table import Table
sys.path.insert(0, 'src/lib'); import p2
from nsstoolsdr4.astroproc import create_binned_epoch_astrometry
OWN = '--own' in sys.argv; CAND = 'results/p3/own_orbits_table.csv' if OWN else 'data/bh_two_body_orbit.csv'; SUF = '_own' if OWN else ''
AU_KM, DAY_S, J2017_5 = 1.495978707e8, 86400.0, 2457936.875
c = pd.read_csv(CAND); r = c[c.refute_reason == 'luminous companion'].iloc[0]; sid = int(r.source_id)
b = create_binned_epoch_astrometry(p2._df(Table.read(f'data/p3/{sid}/EPOCH_ASTROMETRY.xml')))
t = np.asarray(b.time_jd, float); w = np.asarray(b.pos_al, float); sw = np.asarray(b.pos_al_err, float)
psi = np.asarray(b.scan_angle, float); s, co = np.sin(psi), np.cos(psi); pf = np.asarray(b.parallax_factor, float); ta = (t - J2017_5) / 365.25
e, P = r.eccentricity, r.period
E = p2.kepler_E(2 * np.pi * (t - (J2017_5 + r.t_periastron)) / P, e); X, Y = np.cos(E) - e, np.sqrt(1 - e ** 2) * np.sin(E)
lin = np.c_[s, co, s * ta, co * ta, pf]; M = np.c_[lin, co * X, co * Y, s * X, s * Y]   # A（δ·X）、F（δ·Y）、B（α*·X）、G（α*·Y）
def fit(D):
    Dw = D / sw[:, None]; x, *_ = np.linalg.lstsq(Dw, w / sw, rcond=None); return x, np.linalg.inv(Dw.T @ Dw), np.sum((w / sw - Dw @ x) ** 2)
x1, _, chi1 = fit(lin); x2, C, chi2 = fit(M)
S = np.random.default_rng(1).multivariate_normal(x2[5:9], C[5:9, 5:9], 4000)
def geo(A, F, B, G):
    p = np.hypot(A + G, B - F); q = np.hypot(A - G, B + F); return (p + q) / 2, (p - q) / (p + q)
a0, ci = geo(*x2[5:9]); a0s, cis = geo(S[:, 0], S[:, 1], S[:, 2], S[:, 3])
plxc = r.parallax - r.tentative_parallax_bias
a1sini = r.semi_amplitude_primary * P * DAY_S * np.sqrt(1 - e ** 2) / (2 * np.pi) / AU_KM
ratio = a0s / plxc / (a1sini / np.sqrt(1 - cis ** 2))
q16, q50, q84 = np.percentile(ratio, [16, 50, 84])
txt = (f'{sid}（SB1，P={P:.2f} 天，K={r.semi_amplitude_primary:.1f} km/s）：N={len(w)} 次过境；单星模型约化 χ² = {chi1 / (len(w) - 5):.2f}；'
       f'加轨道 Δχ² = {chi1 - chi2:.1f}（4 个自由度）\n'
       f'  光心 a0 = {a0:.3f} mas（16–84%：{np.percentile(a0s, 16):.3f}–{np.percentile(a0s, 84):.3f}），cos i = {ci:.2f}，'
       f'a1 sin i = {a1sini:.3f} AU，ϖ_corr = {plxc:.3f} mas\n'
       f'  (a0/ϖ)/a1 = {q50:.2f}（16–84%：{q16:.2f}–{q84:.2f}）；暗伴星应为 1；小于 1 → 光心被发光伴星拉向质心。\n')
open(f'results/p3/luminous{SUF}.txt', 'w').write(txt); print(txt)
