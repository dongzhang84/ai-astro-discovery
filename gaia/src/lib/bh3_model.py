"""BH3 联合模型的公共部分：读输入、建 kepmodel 模型、从网格最佳点出发拟合。Phase 1 的脚本共用。不读 data/bh3/answer/。"""
import numpy as np, pandas as pd
import kepmodel.astrorv as kar
from kepmodel.astro import AstroModel
from kepmodel.rv import RvModel
from spleaf import term

T_REF = 2457936.0   # J2017.5，M0 是这一时刻的平近点角

def load():
    A = pd.read_csv('results/03_bh3_astrometry.csv'); R = pd.read_csv('results/03_bh3_rv.csv')
    return A, R

def build(A, R):
    """天体测量：沿扫描位置 = 五个天体测量参数 + 轨道；视向速度（m/s）= 常数 + 轨道。各带一个抖动项（初值 0）。"""
    ta = A.time_jd.values - T_REF; psi = A.scan_angle_rad.values; s, c = np.sin(psi), np.cos(psi)
    astro = AstroModel(ta, A.pos_al_mas.values, c, s, err=term.Error(A.pos_al_err_mas.values), jit=term.Jitter(0.0))
    for d, n in [(s, 'ra'), (c, 'dec'), (s * ta / 365.25, 'pmra'), (c * ta / 365.25, 'pmdec'), (A.parallax_factor_al.values, 'plx')]:
        astro.add_lin(d, n)
    rv = RvModel(R.time_jd.values - T_REF, R.rv_kms.values * 1e3, err=term.Error(R.rv_err_kms.values * 1e3), jit=term.Jitter(0.0))
    rv.add_lin(np.ones(len(R)), 'offset')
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
