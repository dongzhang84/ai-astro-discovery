"""诊断：官方 AstroSpectroSB1 解列出的 K1 是否等于“固定官方 P、e、近心点时刻，只用视向速度线性拟合”的 K1。属于比较阶段，读 answer/。

用法（在 gaia/ 下）：.venv/bin/python -I src/16_nss_k1_check.py
对每个源：v = γ + c1 cos ν + c2 sin ν（加权线性最小二乘），K = sqrt(c1² + c2²)，ν 由官方 P、e、t_periastron（相对 J2017.5 = JD 2457936.875）算。
同时列出由官方几何参数推出的 K = 2π a0 sin i / (ϖ P sqrt(1−e²))。输出 results/p2/nss_k1_check.txt
"""
import numpy as np, pandas as pd
AU_KM, DAY_S, J2017_5 = 1.495978707e8, 86400.0, 2457936.875
def kepE(M, e):
    E = M + e * np.sin(M)
    for _ in range(60): E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E
lines = []
for name in ['BH3', 'BH12', 'BH26']:
    N = pd.read_csv(f'data/p2/{name}/answer/nss_two_body_orbit.csv'); n = N[N.solution_type == 'AstroSpectroSB1'].iloc[0]
    R = pd.read_csv(f'results/p2/{name}_rv.csv')
    M = 2 * np.pi * (R.time_jd.values - (J2017_5 + n.t_periastron)) / n.period
    E = kepE(M, n.eccentricity); nu = 2 * np.arctan2(np.sqrt(1 + n.eccentricity) * np.sin(E / 2), np.sqrt(1 - n.eccentricity) * np.cos(E / 2))
    X = np.c_[np.ones_like(nu), np.cos(nu), np.sin(nu)] / R.rv_err_kms.values[:, None]
    x, *_ = np.linalg.lstsq(X, R.rv_kms.values / R.rv_err_kms.values, rcond=None)
    cov = np.linalg.inv(X.T @ X); K = np.hypot(x[1], x[2]); Kerr = np.sqrt((x[1] ** 2 * cov[1, 1] + x[2] ** 2 * cov[2, 2] + 2 * x[1] * x[2] * cov[1, 2])) / K
    Kgeo = 2 * np.pi * (n.semi_major_axis / n.parallax) * np.sin(np.radians(n.inclination)) * AU_KM / (n.period * DAY_S * np.sqrt(1 - n.eccentricity ** 2))
    lines.append(f'{name}：官方列出 K1 = {n.semi_amplitude_primary:.2f} ± {n.semi_amplitude_primary_error:.2f}；'
                 f'只用视向速度、固定官方 P/e/Tp 拟合 K1 = {K:.2f} ± {Kerr:.2f}；由官方几何参数推出 K1 = {Kgeo:.2f}（km/s）')
txt = '\n'.join(lines) + '\n'; open('results/p2/nss_k1_check.txt', 'w').write(txt); print(txt)
