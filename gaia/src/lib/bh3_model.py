"""BH3 联合模型的公共部分：读输入、建 kepmodel 模型、从网格最佳点出发拟合。Phase 1 的脚本共用。不读 data/bh3/answer/。"""
import numpy as np, pandas as pd
import kepmodel.astrorv as kar
from kepmodel.astro import AstroModel
from kepmodel.rv import RvModel
from spleaf import term

T_REF = 2457936.0     # 计时零点（任意取的整数儒略日；M0 是这一时刻的平近点角）。不是 J2017.5
J2017_5 = 2457936.875 # Gaia DR4 参考历元 J2017.5；t_periastron 等相对它
PLX_SYS = 0.007       # 视差零点的系统不确定度（mas），同 Gaia Collaboration, Mazeh et al. (2026) 2.1 节

def bias():
    """tentative_parallax_bias（gaia_source），视差零点偏差，mas。"""
    return float(pd.read_csv('data/bh3/gaia_source.csv').tentative_parallax_bias.iloc[0])

def load(dbias=0.0):
    """视差零点放进拟合：沿扫描位置扣掉 (bias + dbias) × 视差因子，拟合出的视差就是改正后视差，联合模型的 a0 = a1·ϖ 才自洽。
    dbias 用来估计零点系统误差的影响（见 zp_response）。"""
    A = pd.read_csv('results/03_bh3_astrometry.csv'); R = pd.read_csv('results/03_bh3_rv.csv')
    A['pos_al_mas'] = A.pos_al_mas - (bias() + dbias) * A.parallax_factor_al
    return A, R

def zp_response(fit_at, a1_of):
    """零点系统误差的传播：零点上下各移 PLX_SYS 重新做最佳拟合，返回 d ln a1 / d(零点) 和 d ϖ / d(零点)（每 mas）。
    fit_at(dbias) 返回拟合好的模型；a1_of(m) 返回 (a1, 视差)。"""
    (ap, pp), (am, pm) = a1_of(fit_at(+PLX_SYS)), a1_of(fit_at(-PLX_SYS))
    a0_, _ = a1_of(fit_at(0.0))
    return dict(dlna1=(ap - am) / (2 * PLX_SYS) / a0_, dplx=(pp - pm) / (2 * PLX_SYS))

def load_ground():
    """地面视向速度（5 次，文献抄录，见 data/bh3/ground_rv/）。列与 results/03_bh3_rv.csv 的 time_jd、rv_kms、rv_err_kms 一致。"""
    return pd.read_csv('data/bh3/ground_rv/bh3_ground_rv.csv')

def build(A, R, G=None, ground_offset=False):
    """天体测量：沿扫描位置 = 五个天体测量参数 + 轨道；视向速度（m/s）= 常数 + 轨道。各带一个抖动项（初值 0）。
    G：地面视向速度（可选），和 Gaia RVS 共用一个抖动项；ground_offset=True 时地面数据另加一个零点差 'ground_offset'。"""
    if G is not None:
        R = pd.concat([R.assign(is_ground=0.0), G.assign(is_ground=1.0)], ignore_index=True).sort_values('time_jd', ignore_index=True)
    ta = A.time_jd.values - T_REF; psi = A.scan_angle_rad.values; s, c = np.sin(psi), np.cos(psi)
    astro = AstroModel(ta, A.pos_al_mas.values, c, s, err=term.Error(A.pos_al_err_mas.values), jit=term.Jitter(0.0))
    for d, n in [(s, 'ra'), (c, 'dec'), (s * ta / 365.25, 'pmra'), (c * ta / 365.25, 'pmdec'), (A.parallax_factor_al.values, 'plx')]:
        astro.add_lin(d, n)
    rv = RvModel(R.time_jd.values - T_REF, R.rv_kms.values * 1e3, err=term.Error(R.rv_err_kms.values * 1e3), jit=term.Jitter(0.0))
    rv.add_lin(np.ones(len(R)), 'offset')
    if G is not None and ground_offset:
        rv.add_lin(R.is_ground.values, 'ground_offset')
    m = kar.AstroRvModel(astro, rv); m.fit_lin()
    return m

def add_orbit_from_grid(m, P0, e0, M0_rad):
    """kepmodel 自带的初值估计会自己解 e、M0（对 BH3 给出 e≈0.39，拟合发散）。这里固定用网格搜索的 P、e、M0，
    其余参数（a_s sin i、ω、i、Ω）仍由 kepmodel 的线性方法给出。"""
    orig = kar.tools.solve_eM0
    kar.tools.solve_eM0 = lambda *a, **k: (e0, M0_rad)
    try:
        val, par = m.guess_keplerian_param(P0)
    finally:
        kar.tools.solve_eM0 = orig
    m.add_keplerian(val, par, name='bh')
    return dict(zip(par, val))

def fit_two_stage(m):
    """先固定抖动为 0 拟合，再放开两个抖动项。"""
    m.fit(); stage1 = dict(chi2_astro=m.astro.chi2(), chi2_rv=m.rv.chi2())
    m.set_param(np.array([0.1, 1000.0]), ['astro.cov.jit.sig', 'rv.cov.jit.sig'])
    m.fit_param = m.fit_param + ['astro.cov.jit.sig', 'rv.cov.jit.sig']
    m.fit()
    return stage1
