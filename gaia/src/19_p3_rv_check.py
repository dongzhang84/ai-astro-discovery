"""Phase 3：检验 Gaia RVS 逐次视向速度和发表的天体测量轨道是否相容（复现“inconsistent with RV”这一否定理由）。读候选表（发表轨道）。

用法（在 gaia/ 下；加 --own 则用 src/27_p3_own_orbits.py 自己拟合的轨道，输出加 _own）：.venv/bin/python -I src/19_p3_rv_check.py
对每个有 RVS 数据的源：
  预测：K = 2π a1 sin i / (P √(1−e²))，a1 = a0 / ϖ_corr（暗伴星：可见星绕质心的轨道 = 光心轨道；与 M1 无关），
        v_pred(t) = K [cos(ν+ω) + e cos ω]，ν 由发表的 P、e、t_periastron（相对 J2017.5 = JD 2457936.875）算。
  拟合：v = γ + s · v_pred（γ、s 自由，加权线性最小二乘）。暗伴星应有 s = 1。
  误差：s 的测量误差，加上轨道参数误差传播来的部分（300 组轨道样本各算一次 s 取标准差），平方和开方。
  只有天体测量的解（Orbital）ω、Ω 同加 180° 不可分，s = −1 同样相容，所以看 |s|；AstroSpectroSB1 有视向速度定符号，看 s。
  判断（三类，见 verdict）：偏离 1 超过 3 倍总误差 → 不相容；总误差大到 s=0 和 s=1 分不开（1/σ < 3）、偏离算不出、或自己的轨道误差不可靠 → 无法判断；其余 → 未发现显著偏离。另拟合常数模型 v = γ，看视向速度有没有变化。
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
NS = 300
def s_fit(q, bias, jd, v, ev):
    """给定轨道参数，预测暗伴星时的视向速度曲线，拟合 v = γ + s·v_pred。"""
    e, P, w, inc = q['e'], q['P'], np.radians(q['omega']), np.radians(q['inc'])
    K = 2 * np.pi * q['a0'] / (q['plx'] - bias) * np.sin(inc) * AU_KM / (P * DAY_S * np.sqrt(1 - e ** 2))
    E = kepE(2 * np.pi * (jd - (J2017_5 + q['tp'])) / P, e)
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2)); vp = K * (np.cos(nu + w) + e * np.cos(w))
    X = np.c_[np.ones_like(vp), vp] / ev[:, None]; y = v / ev; x, *_ = np.linalg.lstsq(X, y, rcond=None)
    return x[1], np.sqrt(np.linalg.inv(X.T @ X)[1, 1]), K, vp, np.sum((y - X @ x) ** 2)
OWN_SMP = pd.read_csv('results/p3/own_orbit_samples.csv.gz') if OWN else None
OWN_OK = pd.read_csv('results/p3/own_orbits.csv').set_index('source_id').err_ok if OWN else None   # 自己轨道的误差能不能用（Hessian 正定、e 不在上限）
def orbit_samples(sid, r):
    """轨道样本：自己的轨道用 27_p3_own_orbits.py 的样本（Hessian 协方差）；发表轨道按候选表各参数的误差独立抽样（表里没有这些量的相关系数）。"""
    if OWN:
        return OWN_SMP[OWN_SMP.source_id == sid].to_dict('records')
    rng = np.random.default_rng(sid & 0xFFFFFFFF); out = []
    for _ in range(NS):
        out.append(dict(P=r.period + r.period_error * rng.standard_normal(), e=float(np.clip(r.eccentricity + r.eccentricity_error * rng.standard_normal(), 0, 0.999)),
                        tp=r.t_periastron + r.t_periastron_error * rng.standard_normal(), omega=r.arg_periastron + r.arg_periastron_error * rng.standard_normal(),
                        inc=r.inclination + r.inclination_error * rng.standard_normal(), a0=r.semi_major_axis + r.semi_major_axis_error * rng.standard_normal(),
                        plx=r.parallax + np.hypot(r.parallax_error, 0.007) * rng.standard_normal()))
    return out
def verdict(sid, dev, st):
    """三类：无法判断（偏离算不出；自己的轨道误差无法估计或不可靠；总误差大到 s=0 和 s=1 在 3σ 内分不开）、不相容（偏离 > 3σ）、未发现显著偏离。"""
    if OWN and not bool(OWN_OK.get(sid, False)): return dict(结论='无法判断', 理由='自己的轨道误差无法估计或不可靠（Hessian 失败或 e 在上限）')
    if not (np.isfinite(dev) and np.isfinite(st)): return dict(结论='无法判断', 理由='偏离算不出')
    if 1 / st < 3: return dict(结论='无法判断', 理由=f'总误差 {st:.2f}：s=0 和 s=1 分不开')
    return dict(结论='不相容' if abs(dev) > 3 else '未发现显著偏离', 理由='')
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
    nominal = dict(P=r.period, e=r.eccentricity, tp=r.t_periastron, omega=r.arg_periastron, inc=r.inclination, a0=r.semi_major_axis, plx=r.parallax)
    s, ss, K, vp, chi2 = s_fit(nominal, r.tentative_parallax_bias, jd, v, ev)
    # 轨道参数误差的传播：对每组轨道样本重算 s，σ_轨道 = 样本 s 的标准差；总误差 σ = √(σ_s² + σ_轨道²)
    sm = orbit_samples(sid, r); s_k = np.array([s_fit(q, r.tentative_parallax_bias, jd, v, ev)[0] for q in sm])
    s_orb = np.std(s_k) if len(s_k) else np.nan; st = np.hypot(ss, s_orb)
    absmode = r.solution_type != 'AstroSpectroSB1'      # 只有天体测量的解：ω、Ω 同加 180° 不可分，s = −1 同样相容，只看 |s|
    dev = (abs(s) - 1) / st if absmode else (s - 1) / st
    chi2_const = np.sum(((v - np.average(v, weights=ev ** -2)) / ev) ** 2)
    rows.append(dict(source_id=sid, 官方=group, 解类型=r.solution_type, n_rv=len(t), K预测=K, 预测峰峰=np.ptp(vp), rv误差中位数=np.median(ev),
                     s=s, s测量误差=ss, s轨道误差=s_orb, 判据='|s|' if absmode else 's', 偏离σ=dev, chi2=chi2, chi2_常数=chi2_const,
                     **verdict(sid, dev, st)))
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
