"""Phase 2 的通用流程：任一源的输入整理、周期搜索、kepmodel 拟合、emcee 后验、推导量。做法与 Phase 1（BH3）相同。
不读 data/p2/<名字>/answer/。M1 取 data/bh_two_body_orbit.csv 的 m1（Gaia Collaboration, Mazeh et al. 2026 的恒星模型结果；轨道本身给不出 M1）。
用到的数据与官方解相同：天体测量按官方解的标记（EPOCH_FLAGS_NSS）合并过境；视向速度只在官方解用了时才用（rv_used）。"""
import io, contextlib, time
import numpy as np, pandas as pd
from astropy.table import Table
import kepmodel.astrorv as kar
import kepmodel.astro as kast
from kepmodel.astro import AstroModel
from kepmodel.rv import RvModel
from spleaf import term

T_REF = 2457936.0   # 计时零点（任意取的整数儒略日，与 Phase 1 一致）。J2017.5 = JD 2457936.875，比较近心点时刻时用后者
AU_KM, DAY_S = 1.495978707e8, 86400.0

def _df(t):
    return pd.DataFrame({c: (list(t[c]) if t[c].dtype == object or t[c].ndim > 1 else t[c]) for c in t.colnames})

def inputs(name):
    """整理输入，写 results/p2/<名字>_astrometry.csv、_rv.csv，返回说明文字。"""
    from nsstoolsdr4.astroproc import create_binned_epoch_astrometry_from_nss_flags
    D = f'data/p2/{name}'
    a = _df(Table.read(f'{D}/EPOCH_ASTROMETRY.xml')); f = _df(Table.read(f'{D}/EPOCH_FLAGS_NSS.xml'))
    # solution_id 是整批处理的编号，不区分解；按 solution_type 区分。BH1 例：同时有 OpticalPair 和 Orbital。
    # 取双体轨道解：优先 AstroSpectroSB1（天体测量 + 视向速度），其次 Orbital 一类；其余（OpticalPair 等）不用。
    sols = f.groupby('solution_type').agg(n=('transit_id', 'size'), al=('al_used', 'sum'), rv=('rv_used', 'sum'))
    pref = ['AstroSpectroSB1', 'Orbital', 'OrbitalTargetedSearch', 'OrbitalTargetedSearchValidated', 'OrbitalAlternative', 'OrbitalAlternativeValidated']
    sid_sol = next(t for t in pref if t in sols.index); fs = f[f.solution_type == sid_sol]
    b = create_binned_epoch_astrometry_from_nss_flags(a, fs)
    A = pd.DataFrame({'transit_id': b.transit_id, 'time_jd': b.time_jd, 'pos_al_mas': b.pos_al, 'pos_al_err_mas': b.pos_al_err,
                      'scan_angle_rad': np.asarray(b.scan_angle, float), 'parallax_factor_al': b.parallax_factor}).sort_values('time_jd', ignore_index=True)
    A.to_csv(f'results/p2/{name}_astrometry.csv', index=False)
    used = set(fs.loc[fs.rv_used.astype(bool), 'transit_id'])
    R = None
    if used:
        rv = Table.read(f'{D}/EPOCH_PARAMETERS_RVS_SINGLE.xml').to_pandas()
        R = pd.DataFrame({'transit_id': rv.transit_id, 'time_jd': rv.obs_time_rv + 2455197.5, 'rv_kms': rv.radial_velocity,
                          'rv_err_kms': rv.radial_velocity_error})
        R = R[R.transit_id.isin(used)].sort_values('time_jd', ignore_index=True)
        R.to_csv(f'results/p2/{name}_rv.csv', index=False)
    info = (f'{name}：标记中的解 ' + '; '.join(f'{i}（天体测量 {int(r.al)}，视向速度 {int(r.rv)}）' for i, r in sols.iterrows())
            + f'；用解 {sid_sol}：{len(A)} 次过境，JD {A.time_jd.min():.0f}–{A.time_jd.max():.0f}，误差中位数 {A.pos_al_err_mas.median():.3f} mas，'
            + (f'{len(R)} 次视向速度（误差中位数 {R.rv_err_kms.median():.2f} km/s）' if R is not None else '无视向速度'))
    return info

def load(name):
    A = pd.read_csv(f'results/p2/{name}_astrometry.csv')
    try: R = pd.read_csv(f'results/p2/{name}_rv.csv')
    except FileNotFoundError: R = None
    return A, R

def kepler_E(M, e):
    E = M + e * np.sin(M)
    for _ in range(50): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E

def _chi2_batch(Mf, y, sig):
    Mw = Mf / sig[None, :, None]; yw = y / sig
    N = np.einsum('kni,knj->kij', Mw, Mw); b = np.einsum('kni,n->ki', Mw, yw)
    x = np.linalg.solve(N, b[..., None])[..., 0]
    return np.sum((yw[None, :] - np.einsum('kni,ki->kn', Mw, x)) ** 2, axis=1)

def period_search(A, R, Pmin=10, Pmax=20000, nP=500):
    """同 Phase 1 第 1 步：(P, e, M0) 网格，线性最小二乘，天体测量 + 视向速度（若有）的 χ² 相加。"""
    ta = A.time_jd.values - T_REF; w = A.pos_al_mas.values; sw = A.pos_al_err_mas.values
    s, c, f = np.sin(A.scan_angle_rad.values), np.cos(A.scan_angle_rad.values), A.parallax_factor_al.values
    Ps = np.geomspace(Pmin, Pmax, nP); es = np.arange(0, 0.951, 0.05); M0s = np.radians(np.arange(0, 360, 10))
    EE, MM = [x.ravel() for x in np.meshgrid(es, M0s, indexing='ij')]
    lin_a = np.c_[s, c, s * ta / 365.25, c * ta / 365.25, f]
    rows = []
    for P in Ps:
        Ea = kepler_E(MM[:, None] + 2 * np.pi * ta[None, :] / P, EE[:, None])
        X, Y = np.cos(Ea) - EE[:, None], np.sqrt(1 - EE[:, None] ** 2) * np.sin(Ea)
        Ma = np.concatenate([np.broadcast_to(lin_a, (len(EE),) + lin_a.shape), np.stack([c * X, c * Y, s * X, s * Y], axis=2)], axis=2)
        ca = _chi2_batch(Ma, w, sw); cr = np.zeros_like(ca)
        if R is not None:
            tr = R.time_jd.values - T_REF
            Er = kepler_E(MM[:, None] + 2 * np.pi * tr[None, :] / P, EE[:, None])
            nu = 2 * np.arctan2(np.sqrt(1 + EE[:, None]) * np.sin(Er / 2), np.sqrt(1 - EE[:, None]) * np.cos(Er / 2))
            cr = _chi2_batch(np.stack([np.ones_like(nu), np.cos(nu), np.sin(nu)], axis=2), R.rv_kms.values, R.rv_err_kms.values)
        k = np.argmin(ca + cr)
        rows.append(dict(P=P, chi2_astro_min=ca.min(), chi2_rv_min=cr.min(), chi2_joint_min=(ca + cr).min(),
                         e_at_joint=EE[k], M0_deg_at_joint=np.degrees(MM[k])))
    d = pd.DataFrame(rows)
    lin = _chi2_batch(np.broadcast_to(lin_a, (1,) + lin_a.shape).copy(), w, sw)[0]
    return d, lin

def _astro(A):
    ta = A.time_jd.values - T_REF; psi = A.scan_angle_rad.values; s, c = np.sin(psi), np.cos(psi)
    am = AstroModel(ta, A.pos_al_mas.values, c, s, err=term.Error(A.pos_al_err_mas.values), jit=term.Jitter(0.0))
    for d, n in [(s, 'ra'), (c, 'dec'), (s * ta / 365.25, 'pmra'), (c * ta / 365.25, 'pmdec'), (A.parallax_factor_al.values, 'plx')]:
        am.add_lin(d, n)
    return am

def build_and_fit(A, R, P0, e0, M0):
    """从网格最佳点出发：先固定抖动为 0 拟合，再放开抖动。有视向速度时用 AstroRvModel（物理参数，assini 为 AU），
    否则用 AstroModel（先 Thiele–Innes，再换成物理参数 P、M0、e、as(mas)、omega、i、bigomega）。"""
    patch = lambda *a, **k: (e0, M0)
    if R is not None:
        rv = RvModel(R.time_jd.values - T_REF, R.rv_kms.values * 1e3, err=term.Error(R.rv_err_kms.values * 1e3), jit=term.Jitter(0.0))
        rv.add_lin(np.ones(len(R)), 'offset')
        m = kar.AstroRvModel(_astro(A), rv); m.fit_lin()
        orig = kar.tools.solve_eM0; kar.tools.solve_eM0 = patch
        try: val, par = m.guess_keplerian_param(P0)
        finally: kar.tools.solve_eM0 = orig
        m.add_keplerian(val, par, name='c'); m.fit()
        jits = ['astro.cov.jit.sig', 'rv.cov.jit.sig']; m.set_param(np.array([0.01, 100.0]), jits)
    else:
        m = _astro(A); m.fit_lin()
        orig = kast.tools.solve_eM0; kast.tools.solve_eM0 = patch
        try: val, par = m.guess_keplerian_param(P0)
        finally: kast.tools.solve_eM0 = orig
        m.add_keplerian(val, par, name='c'); m.fit()
        m.set_keplerian_param('c', ['P', 'M0', 'e', 'as', 'omega', 'i', 'bigomega']); m.fit()
        jits = ['cov.jit.sig']; m.set_param(np.array([0.01]), jits)
    m.fit_param = m.fit_param + jits; m.fit()
    return m

def pname(m, k):
    """统一参数名：AstroRvModel 前缀 astro./rv.，AstroModel 无前缀。"""
    names = m.fit_param
    for cand in [k, 'astro.' + k, k.replace('astro.', '')]:
        if cand in names: return cand
    raise KeyError(k)

def posterior(m, nwalk=40, nstep=40000, burn=8000, thin=20, seed=20261223):
    names = list(m.fit_param); x0 = m.get_param(); ix = {n: i for i, n in enumerate(names)}
    jits = [n for n in names if n.endswith('jit.sig')]
    def lnprob(x):
        if not (0 <= x[ix['kep.c.e']] < 0.99 and 0 < x[ix['kep.c.i']] < np.pi and 1 < x[ix['kep.c.P']] < 50000
                and all(x[ix[j]] >= 0 for j in jits)):
            return -np.inf
        amp = 'kep.c.assini' if 'kep.c.assini' in ix else 'kep.c.as'
        if x[ix[amp]] <= 0: return -np.inf
        try: ll = m.loglike(x)
        except Exception: return -np.inf
        return ll if np.isfinite(ll) else -np.inf
    import emcee
    pe = m.get_param_error(); err = np.asarray(pe[1] if isinstance(pe, tuple) else pe, float)
    err = np.where(np.isfinite(err) & (err > 0), err, np.abs(x0) * 1e-3 + 1e-6)
    rng = np.random.default_rng(seed); p0 = x0 + 0.1 * err * rng.standard_normal((nwalk, len(x0)))
    for j in jits: p0[:, ix[j]] = np.abs(p0[:, ix[j]])
    np.random.seed(seed); t0 = time.time()
    sam = emcee.EnsembleSampler(nwalk, len(x0), lnprob); sam.run_mcmc(p0, nstep, progress=False)
    tau = np.nanmax(sam.get_autocorr_time(discard=burn, quiet=True))
    ch = sam.get_chain(discard=burn, thin=thin, flat=True)
    diag = dict(n=len(ch), sec=time.time() - t0, acc=float(np.mean(sam.acceptance_fraction)), tau=float(tau), neff_over_tau=(nstep - burn) / tau)
    return pd.DataFrame(ch, columns=names), diag

def m2_of(f, m1):
    # 初值取 f + 2·M1 + 1：在正根右边，函数在那里单调上升，牛顿法收敛到正根（原初值对 f≈30 会跑到负根，BH3 第二版首跑得 −0.76）
    m2 = f + 2.0 * m1 + 1.0
    for _ in range(100): m2 = m2 - (m2 ** 3 - f * (m1 + m2) ** 2) / (3 * m2 ** 2 - 2 * f * (m1 + m2))
    return m2

def zp_correct(A, bias):
    """第二版（零点放进拟合）：从沿扫描位置里扣掉 bias × 视差因子，拟合出的视差就是改正后视差，a0 = a1·ϖ 才自洽。见工作文档 4.x 节。"""
    A = A.copy(); A['pos_al_mas'] = A.pos_al_mas - bias * A.parallax_factor_al; return A

PLX_SYS = 0.007   # 视差零点系统不确定度（mas），同 Gaia Collaboration, Mazeh et al. (2026) 2.1 节

def derived(S, bias, m1_mu, m1_sig, has_rv, seed=1, plx_sys=PLX_SYS, zp_in_fit=False, zp_resp=None):
    """zp_in_fit 且有视向速度时，零点系统误差不能只加在视差上（a1 由联合拟合定），按 zp_resp（重拟合量出的 d ln a1/d零点、dϖ/d零点）传到 a1 和视差。"""
    rng = np.random.default_rng(seed)
    g = lambda k: S[k] if k in S else S['astro.' + k]
    P, e, inc = S['kep.c.P'], S['kep.c.e'], S['kep.c.i']
    plx = g('lin.plx') + (bias if zp_in_fit else 0.0)   # plx 统一为改正前的值，便于和 NSS 比
    dz = plx_sys * rng.standard_normal(len(S))
    plx_c = plx - bias + (zp_resp['dplx'] * dz if (zp_in_fit and has_rv and zp_resp) else dz)
    D = pd.DataFrame({'P_d': P, 'e': e, 'i_deg': np.degrees(inc), 'omega_deg': np.degrees(S['kep.c.omega']) % 360,
                      'Omega_deg': np.degrees(S['kep.c.bigomega']) % 360, 'plx_mas': plx, 'plx_corr_mas': plx_c,
                      'pmra_masyr': g('lin.pmra'), 'pmdec_masyr': g('lin.pmdec')})
    if has_rv:
        a1 = S['kep.c.assini'] / np.sin(inc)
        if zp_in_fit:   # 拟合里 a0 = a1·ϖ_corr：光心轨道角大小就是 a1·ϖ_corr
            if zp_resp: a1 = a1 * (1 + zp_resp['dlna1'] * dz)
            D['a0_uncorr_mas'] = a1 * plx_c; D['a0_mas'] = D['a0_uncorr_mas']
        else:
            D['a0_uncorr_mas'] = a1 * plx; D['a0_mas'] = a1 * plx_c
        D['a1_AU'] = a1
        D['K1_kms'] = 2 * np.pi * S['kep.c.assini'] * AU_KM / (P * DAY_S * np.sqrt(1 - e ** 2)); D['gamma_kms'] = S['rv.lin.offset'] / 1e3
    else:
        D['a0_uncorr_mas'] = S['kep.c.as']; D['a0_mas'] = S['kep.c.as']; D['a1_AU'] = S['kep.c.as'] / plx_c
    D['fM_Msun'] = D.a1_AU ** 3 / (P / 365.25) ** 2
    D['M2_Msun'] = m2_of(D.fM_Msun.values, m1_mu + m1_sig * rng.standard_normal(len(D)))
    for j in [c for c in S.columns if c.endswith('jit.sig')]:
        D['jit_' + ('rv_kms' if j.startswith('rv') else 'astro_mas')] = S[j] / (1e3 if j.startswith('rv') else 1)
    return D
