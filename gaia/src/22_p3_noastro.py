"""Phase 3：复现“没有天体测量信号”否定（3 个 SB1 源，Be 星，P≈2000 天）。读候选表的 SB1 轨道（比较阶段）。
用法（在 gaia/ 下；加 --own 则用 src/27_p3_own_orbits.py 自己拟合的轨道，输出加 _own）：.venv/bin/python -I src/22_p3_noastro.py
做法：
  预测：伴星暗时光心轨道 = 可见星轨道，角半长轴 a0 ≥ a1 sin i · ϖ，a1 sin i = K P √(1−e²) / 2π（与 M1 无关）。
  测量：逐次天体测量用 nsstools 默认流程过滤并按过境分箱（没有 NSS 天体测量解，所以不用 NSS 标记）。
        固定 SB1 的 P、e、近心点时刻（相对 J2017.5），沿扫描方向位置对 5 个天体测量参数 + 4 个 Thiele–Innes 常数做线性最小二乘。
        由 Thiele–Innes 算 a0；误差用协方差抽 2000 次。另算只有单星模型时的约化 χ²。
输出：results/p3/noastro.txt
"""
import sys
import numpy as np, pandas as pd
from astropy.table import Table
sys.path.insert(0, 'src/lib'); import p2
from nsstoolsdr4.astroproc import create_binned_epoch_astrometry
OWN = '--own' in sys.argv; CAND = 'results/p3/own_orbits_table.csv' if OWN else 'data/bh_two_body_orbit.csv'; SUF = '_own' if OWN else ''
AU_KM, DAY_S, J2017_5 = 1.495978707e8, 86400.0, 2457936.875
def a0_of(A, B, F, G):
    u = (A ** 2 + B ** 2 + F ** 2 + G ** 2) / 2; v = A * G - B * F
    return np.sqrt(u + np.sqrt(np.maximum(u ** 2 - v ** 2, 0)))
c = pd.read_csv(CAND); rng = np.random.default_rng(1)
out = []
for _, r in c[c.refute_reason == 'no astrometric signal'].iterrows():
    sid = int(r.source_id)
    b = create_binned_epoch_astrometry(p2._df(Table.read(f'data/p3/{sid}/EPOCH_ASTROMETRY.xml')))
    t = np.asarray(b.time_jd, float); w = np.asarray(b.pos_al, float); sw = np.asarray(b.pos_al_err, float)
    psi = np.asarray(b.scan_angle, float); s, co = np.sin(psi), np.cos(psi); pf = np.asarray(b.parallax_factor, float)
    ta = (t - J2017_5) / 365.25
    lin = np.c_[s, co, s * ta, co * ta, pf]
    e, P = r.eccentricity, r.period
    E = p2.kepler_E(2 * np.pi * (t - (J2017_5 + r.t_periastron)) / P, e)
    X, Y = np.cos(E) - e, np.sqrt(1 - e ** 2) * np.sin(E)
    M = np.c_[lin, co * X, co * Y, s * X, s * Y]          # 与 14_p3_bootstrap.py 相同的排列：B、G（dec 方向），A、F（ra 方向）
    def fit(D):
        Dw = D / sw[:, None]; x, *_ = np.linalg.lstsq(Dw, w / sw, rcond=None)
        return x, np.linalg.inv(Dw.T @ Dw), np.sum((w / sw - Dw @ x) ** 2)
    x1, _, chi1 = fit(lin); x2, C2, chi2 = fit(M)
    Bc, Gc, Ac, Fc = x2[5:9]
    a0 = a0_of(Ac, Bc, Fc, Gc)
    S = rng.multivariate_normal(x2[5:9], C2[5:9, 5:9], 2000); a0s = a0_of(S[:, 2], S[:, 0], S[:, 3], S[:, 1])
    a1sini = r.semi_amplitude_primary * P * DAY_S * np.sqrt(1 - e ** 2) / (2 * np.pi) / AU_KM
    pred = a1sini * r.parallax
    n = len(w)
    out.append(f'{sid}：N={n} 次过境；单星模型约化 χ² = {chi1 / (n - 5):.2f}；加轨道后 Δχ² = {chi1 - chi2:.1f}（4 个自由度）\n'
               f'    测得 a0 = {a0:.3f} mas，95% 上限 {np.percentile(a0s, 95):.3f} mas；'
               f'暗伴星预测 a0 ≥ a1 sin i·ϖ = {a1sini:.2f} AU × {r.parallax:.3f} mas = {pred:.2f} mas；预测下限 / 测得上限 = {pred / np.percentile(a0s, 95):.0f}')
txt = '\n'.join(out) + '\n'; open(f'results/p3/noastro{SUF}.txt', 'w').write(txt); print(txt)
