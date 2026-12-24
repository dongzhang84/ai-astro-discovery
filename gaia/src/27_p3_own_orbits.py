"""Phase 3 补：用我们自己的流程，只从逐次数据拟合轨道，不读任何发表的轨道参数。读候选表只为了知道每个源的解类型和否定理由。
用法（在 gaia/ 下）：OMP_NUM_THREADS=1 nice -n 19 .venv/bin/python -I src/27_p3_own_orbits.py
数据：DataLink 的 XML，或批量库的 parquet（src/28_p3_bulk_fetch.py，内容逐行相同）。
天体测量解（Orbital、AstroSpectroSB1；按 NSS 标记挑过境，标记只用来选数据）：
  周期网格 10 天到 3 倍跨度，对数 3000 点；e 0–0.9 步长 0.15；M0 每 30°；每点对 5 个天体测量参数 + 4 个 Thiele–Innes 常数线性最小二乘。
  从最佳格点对 (P, e, M0) 做 Nelder–Mead，线性参数每步重解（剖面 χ²）。
  由 Thiele–Innes 求 a0、i、ω、Ω（ω、Ω 同加 π 不可分，记在 omega_ambiguous）。视差取拟合值。
SB1 解（只有 RVS 逐次视向速度，rv_validity_flag 为真）：
  周期网格 2 天到 3 倍跨度，对数 4000 点；e 0–0.9 步长 0.1；M0 每 20°；v = γ + a cos ν + b sin ν 线性；再 Nelder–Mead。
  K = √(a²+b²)，ω = atan2(−b, a)。
时间：t_periastron 相对 J2017.5（JD 2457936.875），和候选表同约定，方便后面的检验脚本直接替换。
输出：results/p3/own_orbits.csv（每源一行，含 P、e 的误差；hess_ok：剖面 χ² 的 Hessian 正定，否则误差记为无法估计、不出样本；e_boundary：e 停在上限 0.99；err_ok = hess_ok 且不在边界，误差才可用）；results/p3/own_orbit_samples.csv.gz（天体测量解每源 300 组轨道样本，用于误差传播）；results/p3/own_orbits_table.csv（候选表的副本，轨道列换成我们的值，未拟合的源删掉）
"""
import sys, os
import numpy as np, pandas as pd
from astropy.table import Table
from scipy.optimize import minimize
sys.path.insert(0, 'src/lib'); import p2
from nsstoolsdr4.astroproc import create_binned_epoch_astrometry_from_nss_flags
J = 2457936.875
c = pd.read_csv('data/bh_two_body_orbit.csv')
R = ['inconsistent with RV', 'eclipsing', 'too large scan angle signal', 'implausibly large eccentricity', 'no astrometric signal', 'luminous companion']
S = c[c.refute_reason.isin(R)]

def read_epoch(d, xml, bulk):
    """先读 DataLink 的 XML，没有就读批量库取的 parquet（src/28_p3_bulk_fetch.py）。"""
    if os.path.exists(f'{d}/{xml}.xml'): return p2._df(Table.read(f'{d}/{xml}.xml'))
    if os.path.exists(f'{d}/bulk_{bulk}.parquet'):
        import pyarrow.parquet as pq
        t = pq.read_table(f'{d}/bulk_{bulk}.parquet').to_pandas()
        if len(t): return t
    raise FileNotFoundError(2, 'missing', f'{d}/{xml}.xml')

def chi2_lin(D, y, sig):
    Dw = D / sig[:, None]; x, *_ = np.linalg.lstsq(Dw, y / sig, rcond=None); return np.sum((y / sig - Dw @ x) ** 2), x, Dw

def astro_design(A, P, e, M0):
    ta = A.time_jd.values - J; s, co = np.sin(A.scan_angle_rad.values), np.cos(A.scan_angle_rad.values)
    E = p2.kepler_E(M0 + 2 * np.pi * ta / P, e); X, Y = np.cos(E) - e, np.sqrt(1 - e ** 2) * np.sin(E)
    return np.c_[s, co, s * ta / 365.25, co * ta / 365.25, A.parallax_factor_al.values, co * X, co * Y, s * X, s * Y]

def fit_astro(A):
    w, sw = A.pos_al_mas.values, A.pos_al_err_mas.values; span = np.ptp(A.time_jd.values)
    best = (np.inf, None)
    EE, MM = [x.ravel() for x in np.meshgrid(np.arange(0, 0.91, 0.15), np.radians(np.arange(0, 360, 30)), indexing='ij')]
    ta = A.time_jd.values - J; s, co = np.sin(A.scan_angle_rad.values), np.cos(A.scan_angle_rad.values)
    lin = np.c_[s, co, s * ta / 365.25, co * ta / 365.25, A.parallax_factor_al.values]
    for P in np.geomspace(10, 3 * span, 3000):
        Ea = p2.kepler_E(MM[:, None] + 2 * np.pi * ta[None, :] / P, EE[:, None])
        X, Y = np.cos(Ea) - EE[:, None], np.sqrt(1 - EE[:, None] ** 2) * np.sin(Ea)
        Ma = np.concatenate([np.broadcast_to(lin, (len(EE),) + lin.shape), np.stack([co * X, co * Y, s * X, s * Y], axis=2)], axis=2)
        ca = p2._chi2_batch(Ma, w, sw); k = np.argmin(ca)
        if ca[k] < best[0]: best = (ca[k], (P, EE[k], MM[k]))
    f = lambda q: chi2_lin(astro_design(A, q[0], np.clip(q[1], 0, 0.99), q[2]), w, sw)[0]
    r = minimize(f, best[1], method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-6, maxiter=4000))
    P, e, M0 = r.x[0], float(np.clip(r.x[1], 0, 0.99)), r.x[2]
    ch, x, Dw = chi2_lin(astro_design(A, P, e, M0), w, sw); C = np.linalg.inv(Dw.T @ Dw)
    g = geo(x)
    o = dict(P=P, e=e, tp=-M0 * P / (2 * np.pi) % P, **g, plx_err=np.sqrt(C[4, 4]), chi2=ch, n=len(w), chi2_grid=best[0], P_grid=best[1][0], omega_ambiguous=True)
    # 轨道参数误差（给视向速度检验传播用）：剖面 χ² 对 (P, e, M0) 的 Hessian（有限差分）→ 协方差；χ²/自由度 > 1 时放大。
    # 抽 NSAMP 组 (P, e, M0)，每组重解线性参数并按其协方差再抽一次，换算成 a0、i、ω、视差。
    dof = max(len(w) - 12, 1); scale = max(1.0, ch / dof); q0 = np.array([P, e, M0])
    h = np.array([P * 1e-5, 2e-3, 2e-3]); H = np.zeros((3, 3))
    def fq(q): return chi2_lin(astro_design(A, q[0], np.clip(q[1], 0, 0.99), q[2]), w, sw)[0]
    for i in range(3):
        for j in range(3):
            ei, ej = np.eye(3)[i] * h[i], np.eye(3)[j] * h[j]
            H[i, j] = (fq(q0 + ei + ej) - fq(q0 + ei - ej) - fq(q0 - ei + ej) + fq(q0 - ei - ej)) / (4 * h[i] * h[j])
    try:
        Cq = np.linalg.inv(H / 2) * scale; assert np.all(np.linalg.eigvalsh(Cq) > 0); o['hess_ok'] = True
    except Exception:   # Hessian 不正定或不可逆：不编误差，记为无法估计，不出样本
        Cq = None; o['hess_ok'] = False
    # e 停在上限 0.99（人为截断）时最优点在边界上，Hessian 的高斯近似不成立：误差记为不可靠
    o['e_boundary'] = bool(e >= 0.99 - 1e-6); o['err_ok'] = o['hess_ok'] and not o['e_boundary']
    if Cq is None:
        o['P_err'] = o['e_err'] = np.nan
        return o, pd.DataFrame()
    o['P_err'], o['e_err'] = np.sqrt(Cq[0, 0]), np.sqrt(Cq[1, 1])
    rng = np.random.default_rng(1); smp = []
    for qq in rng.multivariate_normal(q0, Cq, NSAMP):
        ee = float(np.clip(qq[1], 0, 0.99)); _, xx, Dw2 = chi2_lin(astro_design(A, qq[0], ee, qq[2]), w, sw)
        xx = rng.multivariate_normal(xx, np.linalg.inv(Dw2.T @ Dw2) * scale)
        smp.append(dict(P=qq[0], e=ee, tp=-qq[2] * qq[0] / (2 * np.pi), **geo(xx)))
    return o, pd.DataFrame(smp)

NSAMP = 300
def geo(x):
    """线性解 → 几何参数。Δδ = A X + F Y，Δα* = B X + G Y。"""
    Ac, Fc, Bc, Gc = x[5:9]
    p, q = np.hypot(Ac + Gc, Bc - Fc), np.hypot(Ac - Gc, Bc + Fc)
    a0, ci = (p + q) / 2, (p - q) / (p + q)
    wpO, wmO = np.arctan2(Bc - Fc, Ac + Gc), np.arctan2(-Bc - Fc, Ac - Gc)
    om, Om = (wpO + wmO) / 2, (wpO - wmO) / 2
    return dict(omega=np.degrees(om) % 360, Omega=np.degrees(Om) % 180, inc=np.degrees(np.arccos(ci)), a0=a0, plx=x[4])

def rv_design(t, P, e, M0):
    E = p2.kepler_E(M0 + 2 * np.pi * (t - J) / P, e); nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return np.c_[np.ones_like(nu), np.cos(nu), np.sin(nu)]

def fit_sb1(t, v, ev):
    span = np.ptp(t); best = (np.inf, None)
    EE, MM = [x.ravel() for x in np.meshgrid(np.arange(0, 0.91, 0.1), np.radians(np.arange(0, 360, 20)), indexing='ij')]
    for P in np.geomspace(2, 3 * span, 4000):
        Er = p2.kepler_E(MM[:, None] + 2 * np.pi * (t[None, :] - J) / P, EE[:, None])
        nu = 2 * np.arctan2(np.sqrt(1 + EE[:, None]) * np.sin(Er / 2), np.sqrt(1 - EE[:, None]) * np.cos(Er / 2))
        cr = p2._chi2_batch(np.stack([np.ones_like(nu), np.cos(nu), np.sin(nu)], axis=2), v, ev); k = np.argmin(cr)
        if cr[k] < best[0]: best = (cr[k], (P, EE[k], MM[k]))
    f = lambda q: chi2_lin(rv_design(t, q[0], np.clip(q[1], 0, 0.99), q[2]), v, ev)[0]
    r = minimize(f, best[1], method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-6, maxiter=4000))
    P, e, M0 = r.x[0], float(np.clip(r.x[1], 0, 0.99)), r.x[2]
    ch, x, _ = chi2_lin(rv_design(t, P, e, M0), v, ev)
    return dict(P=P, e=e, tp=-M0 * P / (2 * np.pi) % P, omega=np.degrees(np.arctan2(-x[2], x[1])) % 360, K=np.hypot(x[1], x[2]),
                gamma=x[0], chi2=ch, n=len(v), chi2_grid=best[0], P_grid=best[1][0], omega_ambiguous=False)

if len(sys.argv) > 1 and sys.argv[1] == '--check':   # 验证模式：对已知源拟合，只打印，不写文件
    for arg in sys.argv[2:]:
        sid, st = arg.split(':'); r = c.set_index('source_id').loc[int(sid)]
        d = f'data/p3/{sid}' if os.path.exists(f'data/p3/{sid}') else arg
        print(sid, st, '官方：', dict(P=r.period, e=r.eccentricity, tp=r.t_periastron, omega=r.arg_periastron, inc=r.inclination, a0=r.semi_major_axis, plx=r.parallax, K=r.semi_amplitude_primary))
    S = pd.DataFrame([dict(source_id=int(a.split(':')[0]), solution_type=a.split(':')[1], refute_reason='check') for a in sys.argv[2:]])
rows = []; samples = []
for _, r in S.iterrows():
    sid = int(r.source_id); d = f'data/p3/{sid}'
    try:
        if r.solution_type == 'SB1':
            T = read_epoch(d, 'EPOCH_PARAMETERS_RVS_SINGLE', 'rv')
            T = T[T.rv_validity_flag.astype(bool)].dropna(subset=['radial_velocity', 'radial_velocity_error'])
            o = fit_sb1(T.obs_time_rv.values + 2455197.5, T.radial_velocity.values, T.radial_velocity_error.values)
        else:
            a = read_epoch(d, 'EPOCH_ASTROMETRY', 'ea'); fl = read_epoch(d, 'EPOCH_FLAGS_NSS', 'fl')
            b = create_binned_epoch_astrometry_from_nss_flags(a, fl[fl.solution_type == r.solution_type])
            A = pd.DataFrame({'time_jd': b.time_jd, 'pos_al_mas': b.pos_al, 'pos_al_err_mas': b.pos_al_err,
                              'scan_angle_rad': np.asarray(b.scan_angle, float), 'parallax_factor_al': b.parallax_factor})
            o, smp = fit_astro(A); smp['source_id'] = sid; samples.append(smp)
    except FileNotFoundError as ex:
        print(f'{sid}：缺数据 {os.path.basename(ex.filename or "")}', flush=True); continue
    o.update(source_id=sid, solution_type=r.solution_type, refute_reason=r.refute_reason); rows.append(o)
    print(f'{sid} {r.solution_type:15s} P={o["P"]:.3f}（网格 {o["P_grid"]:.3f}） e={o["e"]:.3f} N={o["n"]}', flush=True)
O = pd.DataFrame(rows)
if O.empty: print('没有可拟合的源'); sys.exit()
if len(sys.argv) > 1 and sys.argv[1] == '--check':
    print(O.drop(columns=['refute_reason']).to_string()); sys.exit()
O.to_csv('results/p3/own_orbits.csv', index=False, float_format='%.8g')
pd.concat(samples).to_csv('results/p3/own_orbit_samples.csv.gz', index=False, float_format='%.8g')
# 候选表副本：轨道列换成我们的值
T = c.set_index('source_id').loc[O.source_id].copy()
for _, o in O.iterrows():
    s = o.source_id
    T.loc[s, ['period', 'eccentricity', 't_periastron', 'arg_periastron']] = [o.P, o.e, o.tp, o.omega]
    if o.solution_type == 'SB1': T.loc[s, 'semi_amplitude_primary'] = o.K; T.loc[s, ['inclination', 'semi_major_axis']] = np.nan
    else: T.loc[s, ['inclination', 'semi_major_axis', 'parallax']] = [o.inc, o.a0, o.plx]; T.loc[s, 'semi_amplitude_primary'] = np.nan
T.reset_index().to_csv('results/p3/own_orbits_table.csv', index=False)
print(f'拟合 {len(O)} 个源')
