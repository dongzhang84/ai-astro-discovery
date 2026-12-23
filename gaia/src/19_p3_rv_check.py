"""Phase 3：检验 Gaia RVS 逐次视向速度和发表的天体测量轨道是否相容（复现“inconsistent with RV”这一否定理由）。读候选表（发表轨道）。

用法（在 gaia/ 下；加 --own 则用 src/27_p3_own_orbits.py 自己拟合的轨道，输出加 _own）：.venv/bin/python -I src/19_p3_rv_check.py
对每个有 RVS 数据的源：
  预测：K = 2π a1 sin i / (P √(1−e²))，a1 = a0 / ϖ_corr（暗伴星：可见星绕质心的轨道 = 光心轨道；与 M1 无关），
        v_pred(t) = K [cos(ν+ω) + e cos ω]，ν 由发表的 P、e、t_periastron（相对 J2017.5 = JD 2457936.875）算。
  拟合：v = γ + s · v_pred（γ、s 自由，加权线性最小二乘）。暗伴星应有 s = 1。
  另拟合常数模型 v = γ，看视向速度有没有变化。
  判断：|s − 1| > 3σ_s，或者预测振幅明显而视向速度没有变化（s 与 0 相容、与 1 不相容）→ 不相容。
只用 rv_validity_flag 为真的点。输出 results/p3/rv_check.csv、rv_check.txt
"""
import os, glob
import sys
import numpy as np, pandas as pd
from astropy.table import Table
OWN = '--own' in sys.argv; CAND = 'results/p3/own_orbits_table.csv' if OWN else 'data/bh_two_body_orbit.csv'; SUF = '_own' if OWN else ''
AU_KM, DAY_S, J2017_5 = 1.495978707e8, 86400.0, 2457936.875
def kepE(M, e):
    E = M + e * np.sin(M)
    for _ in range(80): E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E
c = pd.read_csv(CAND).set_index('source_id')
rows = []
for d in sorted(glob.glob('data/p3/[0-9]*')):
    sid = int(os.path.basename(d)); f = f'{d}/EPOCH_PARAMETERS_RVS_SINGLE.xml'
    if sid not in c.index or not (c.loc[sid].refute_reason == 'inconsistent with RV' or (c.loc[sid].confidence_level == 1 and c.loc[sid].solution_type == 'Orbital')):
        continue
    r = c.loc[sid]; group = '可靠' if r.confidence_level == 1 else '视向速度否定'
    if not os.path.exists(f):
        rows.append(dict(source_id=sid, 官方=group, n_rv=0, 结论='无 RVS 数据')); continue
    t = Table.read(f).to_pandas()
    if 'rv_validity_flag' in t: t = t[t.rv_validity_flag.astype(bool)]
    t = t.dropna(subset=['radial_velocity', 'radial_velocity_error'])
    if len(t) < 5:
        rows.append(dict(source_id=sid, 官方=group, n_rv=len(t), 结论='有效视向速度少于 5 次')); continue
    jd = t.obs_time_rv.values + 2455197.5; v = t.radial_velocity.values; ev = t.radial_velocity_error.values
    plxc = r.parallax - r.tentative_parallax_bias; a1 = r.semi_major_axis / plxc
    e, P, w, inc = r.eccentricity, r.period, np.radians(r.arg_periastron), np.radians(r.inclination)
    K = 2 * np.pi * a1 * np.sin(inc) * AU_KM / (P * DAY_S * np.sqrt(1 - e ** 2))
    E = kepE(2 * np.pi * (jd - (J2017_5 + r.t_periastron)) / P, e)
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    vp = K * (np.cos(nu + w) + e * np.cos(w))
    X = np.c_[np.ones_like(vp), vp] / ev[:, None]; y = v / ev
    x, *_ = np.linalg.lstsq(X, y, rcond=None); cov = np.linalg.inv(X.T @ X)
    s, ss = x[1], np.sqrt(cov[1, 1]); chi2 = np.sum((y - X @ x) ** 2)
    chi2_s1 = np.sum(((v - vp - np.average(v - vp, weights=ev ** -2)) / ev) ** 2)
    chi2_const = np.sum(((v - np.average(v, weights=ev ** -2)) / ev) ** 2)
    bad = (abs(abs(s) - 1) > 3 * ss) if OWN else (abs(s - 1) > 3 * ss)   # 自己的天体测量轨道 ω 有 180° 模糊，只看 |s|
    rows.append(dict(source_id=sid, 官方=group, n_rv=len(t), K预测=K, 预测峰峰=np.ptp(vp), rv误差中位数=np.median(ev), s=s, s误差=ss,
                     s偏离σ=(s - 1) / ss, chi2_自由s=chi2, chi2_s等于1=chi2_s1, chi2_常数=chi2_const, 结论='不相容' if bad else '相容'))
T = pd.DataFrame(rows); T.to_csv(f'results/p3/rv_check{SUF}.csv', index=False, float_format='%.5g')
cm = pd.crosstab(T.官方, T.结论, margins=True)
# 约定检验：BH3、BH12、BH26（AstroSpectroSB1，RVS 数据在 results/p2/<名>_rv.csv）用同一预测，s 应为 1
val = []
cn = c.dropna(subset=['gaia_black_hole_name']).reset_index().set_index('gaia_black_hole_name')
for nm in ([] if OWN else ['BH3', 'BH12', 'BH26']):
    r = cn.loc['Gaia-' + nm]; R = pd.read_csv(f'results/p2/{nm}_rv.csv'); e, w = r.eccentricity, np.radians(r.arg_periastron)
    K = 2 * np.pi * r.semi_major_axis / (r.parallax - r.tentative_parallax_bias) * np.sin(np.radians(r.inclination)) * AU_KM / (r.period * DAY_S * np.sqrt(1 - e ** 2))
    E = kepE(2 * np.pi * (R.time_jd.values - (J2017_5 + r.t_periastron)) / r.period, e)
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2)); vp = K * (np.cos(nu + w) + e * np.cos(w))
    ev = R.rv_err_kms.values; X = np.c_[np.ones_like(vp), vp] / ev[:, None]; x, *_ = np.linalg.lstsq(X, R.rv_kms.values / ev, rcond=None)
    val.append(f'{nm}：K 预测 {K:.2f} km/s，s = {x[1]:.3f} ± {np.sqrt(np.linalg.inv(X.T @ X)[1, 1]):.3f}')
txt = f'混淆矩阵（行：官方，列：我们）：\n{cm.to_string()}\n\n' + T.to_string(index=False, float_format=lambda v: f'{v:.4g}') + '\n\n约定检验（应为 s≈1）：\n' + '\n'.join(val) + '\n'
open(f'results/p3/rv_check{SUF}.txt', 'w').write(txt); print(txt)
