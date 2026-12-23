"""Phase 1 第 6 步：把我们的 BH3 结果和官方结果比较。整个 Phase 1 只有这个脚本读 data/bh3/answer/。

用法（在 gaia/ 下）：.venv/bin/python -I src/07_bh3_compare.py
比较对象：
  1. Gaia DR4 nss_two_body_orbit 的 AstroSpectroSB1 解（data/bh3/answer/nss_two_body_orbit.csv）：与我们用的数据完全相同（52 次过境 + 17 次 RVS），是主要的比较。
  2. Gaia Collaboration, Mazeh et al. (2026) 表 1：加了地面视向速度（Gaia Collaboration, Panuzzo et al. 2024；Vanden Broeck et al. 2026），只作参考。数值从论文 PDF 抄录。
差别用 σ 表示：|我们 − 官方| / sqrt(σ_我们² + σ_官方²)。两边用的是同一份数据，所以这个 σ 会高估一致程度，只作粗略参考。
输出：results/07_bh3_compare.csv、results/07_bh3_compare.txt
"""
import numpy as np, pandas as pd

T_REF = 2457936.0   # J2017.5，Gaia DR4 参考历元；假定 nss_two_body_orbit 的 t_periastron 是相对它的天数（档案的列说明没有写参考点）
q = pd.read_csv('results/05_bh3_posterior.csv', index_col=0)
z = np.load('data/large/05_bh3_chain.npz', allow_pickle=True)
D = pd.DataFrame(z['derived'].astype(float), columns=[str(c) for c in z['derived_names']])
D['a0_uncorr_mas'] = D.a1_AU * D.plx_mas
D['Tperi_rel_d'] = D.Tperi_jd - T_REF
def ours(k):
    p16, p50, p84 = np.percentile(D[k], [16, 50, 84]); return p50, (p84 - p16) / 2

n = pd.read_csv('data/bh3/answer/nss_two_body_orbit.csv').iloc[0]
assert n.solution_type == 'AstroSpectroSB1'
gs = pd.read_csv('data/bh3/gaia_source.csv').iloc[0]
rows = []
def add(name, unit, k, off, off_err, ref):
    m, s = ours(k); d = (m - off) / np.hypot(s, off_err) if off_err > 0 else np.nan
    rows.append(dict(量=name, 单位=unit, 我们=m, 我们误差=s, 官方=off, 官方误差=off_err, 差=m - off, 差_sigma=d, 对比=ref))
NSS = 'DR4 NSS AstroSpectroSB1'
add('周期 P', 'd', 'P_d', n.period, n.period_error, NSS)
add('偏心率 e', '', 'e', n.eccentricity, n.eccentricity_error, NSS)
add('倾角 i', 'deg', 'i_deg', n.inclination, n.inclination_error, NSS)
add('近星点幅角 ω', 'deg', 'omega_deg', n.arg_periastron, n.arg_periastron_error, NSS)
add('升交点 Ω', 'deg', 'Omega_deg', n.pos_ascending_node, n.pos_ascending_node_error, NSS)
add('近心点时刻 − J2017.5', 'd', 'Tperi_rel_d', n.t_periastron, n.t_periastron_error, NSS)
add('视差（未改正）', 'mas', 'plx_mas', n.parallax, n.parallax_error, NSS)
add('自行 μα*', 'mas/yr', 'pmra_masyr', n.pmra, n.pmra_error, NSS)
add('自行 μδ', 'mas/yr', 'pmdec_masyr', n.pmdec, n.pmdec_error, NSS)
add('a0（用未改正视差）', 'mas', 'a0_uncorr_mas', n.semi_major_axis, n.semi_major_axis_error, NSS)
add('K1', 'km/s', 'K1_kms', n.semi_amplitude_primary, n.semi_amplitude_primary_error, NSS)
add('系统速度 γ', 'km/s', 'gamma_kms', n.center_of_mass_velocity, n.center_of_mass_velocity_error, NSS)
add('天体测量抖动', 'mas', 'jit_astro_mas', n.astrometric_jitter, 0.0, NSS)
# NSS 解推出的 M2：同样的 M1 = 0.81，a0 用改正视差（NSS 视差 − bias）
a1_nss = n.semi_major_axis / n.parallax; plx_c_nss = n.parallax - gs.tentative_parallax_bias
fM_nss = a1_nss ** 3 / (n.period / 365.25) ** 2
from scipy.optimize import brentq
M2_nss = brentq(lambda m2: m2 ** 3 - fM_nss * (0.81 + m2) ** 2, 1, 200)
rel = np.sqrt((3 * n.semi_major_axis_error / n.semi_major_axis) ** 2 + (2 * n.period_error / n.period) ** 2 + (3 * n.parallax_error / n.parallax) ** 2)
add('质量函数 f_M（a1 = a0/ϖ）', 'Msun', 'fM_Msun', fM_nss, fM_nss * rel, NSS + '（推导，不计相关）')
# Mazeh 表 1（加地面视向速度）
MZ = 'Mazeh et al. (2026) 表 1'
add('周期 P', 'd', 'P_d', 4399.63, 29.11, MZ)
add('偏心率 e', '', 'e', 0.7393, 0.0016, MZ)
add('改正视差 ϖ_corr', 'mas', 'plx_corr_mas', 1.715, 0.012, MZ)
add('a0', 'mas', 'a0_mas', 28.15, 0.16, MZ)
add('M2（M1 = 0.81 ± 0.05）', 'Msun', 'M2_Msun', 31.11, 0.61, MZ)
T = pd.DataFrame(rows); T.to_csv('results/07_bh3_compare.csv', index=False, float_format='%.6g')
fmt = lambda v: f'{v:.6g}'
txt = T.to_string(index=False, float_format=fmt) + f'\n\nNSS 解推出的 M2（M1 = 0.81，不计误差）= {M2_nss:.2f} Msun；NSS 改正视差 = {plx_c_nss:.4f} mas\n'
open('results/07_bh3_compare.txt', 'w').write(txt); print(txt)
