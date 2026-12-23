"""Phase 3 第 2 步：对一个或多个源做自助法检验（仿 Gaia Collaboration, Mazeh et al. 2026 附录 A，但用我们自己的流程）。不读发表的轨道解。

用法（在 gaia/ 下）：OMP_NUM_THREADS=1 nice -n 19 .venv/bin/python -I src/14_p3_bootstrap.py [source_id ...]   默认 data/p3/ 下全部
每个源：按官方标记（Orbital 解）合并过境，得 N 次过境；
  原始数据和 NBOOT 次有放回重抽（N 取 N）各做一次：粗网格周期搜索（P 10 天到 3 倍观测跨度，对数 300 点；e 0–0.9 步长 0.15；M0 每 30°），
  从网格最佳点用 kepmodel 精修（Thiele–Innes → 物理参数，不加抖动）。记录 P、a0、e。精修失败时记网格的 P，a0 记空。
随机种子 = source_id 的低 32 位，结果可重复。输出 results/p3/boot_<source_id>.csv（第 0 行是原始数据），已有的跳过。
"""
import sys, os, io, glob, contextlib, time
import numpy as np, pandas as pd
from astropy.table import Table
sys.path.insert(0, 'src/lib'); import p2
import kepmodel.astro as kast
from nsstoolsdr4.astroproc import create_binned_epoch_astrometry_from_nss_flags

NBOOT = 100
os.makedirs('results/p3', exist_ok=True)

def load(sid):
    D = f'data/p3/{sid}'
    a = p2._df(Table.read(f'{D}/EPOCH_ASTROMETRY.xml')); f = p2._df(Table.read(f'{D}/EPOCH_FLAGS_NSS.xml'))
    f = f[f.solution_type == 'Orbital']
    b = create_binned_epoch_astrometry_from_nss_flags(a, f)
    return pd.DataFrame({'time_jd': b.time_jd, 'pos_al_mas': b.pos_al, 'pos_al_err_mas': b.pos_al_err,
                         'scan_angle_rad': np.asarray(b.scan_angle, float), 'parallax_factor_al': b.parallax_factor}).sort_values('time_jd', ignore_index=True)

def search(A):
    span = A.time_jd.max() - A.time_jd.min()
    ta = A.time_jd.values - p2.T_REF; w = A.pos_al_mas.values; sw = A.pos_al_err_mas.values
    s, c, f = np.sin(A.scan_angle_rad.values), np.cos(A.scan_angle_rad.values), A.parallax_factor_al.values
    es = np.arange(0, 0.91, 0.15); M0s = np.radians(np.arange(0, 360, 30))
    EE, MM = [x.ravel() for x in np.meshgrid(es, M0s, indexing='ij')]
    lin = np.c_[s, c, s * ta / 365.25, c * ta / 365.25, f]
    best = (np.inf, None)
    for P in np.geomspace(10, 3 * span, 300):
        Ea = p2.kepler_E(MM[:, None] + 2 * np.pi * ta[None, :] / P, EE[:, None])
        X, Y = np.cos(Ea) - EE[:, None], np.sqrt(1 - EE[:, None] ** 2) * np.sin(Ea)
        Ma = np.concatenate([np.broadcast_to(lin, (len(EE),) + lin.shape), np.stack([c * X, c * Y, s * X, s * Y], axis=2)], axis=2)
        ca = p2._chi2_batch(Ma, w, sw); k = np.argmin(ca)
        if ca[k] < best[0]: best = (ca[k], (P, EE[k], MM[k]))
    return best[1]

def refine(A, P0, e0, M0):
    m = p2._astro(A); m.fit_lin()
    orig = kast.tools.solve_eM0; kast.tools.solve_eM0 = lambda *a, **k: (e0, M0)
    try: val, par = m.guess_keplerian_param(P0)
    finally: kast.tools.solve_eM0 = orig
    m.add_keplerian(val, par, name='c'); m.fit()
    m.set_keplerian_param('c', ['P', 'M0', 'e', 'as', 'omega', 'i', 'bigomega']); m.fit()
    return m.get_param('kep.c.P'), abs(m.get_param('kep.c.as')), m.get_param('kep.c.e'), m.chi2()

sids = sys.argv[1:] or sorted(os.path.basename(d) for d in glob.glob('data/p3/*') if os.path.exists(f'{d}/EPOCH_FLAGS_NSS.xml'))
for sid in sids:
    out = f'results/p3/boot_{sid}.csv'
    if os.path.exists(out): continue
    t0 = time.time(); A = load(sid); N = len(A)
    rng = np.random.default_rng(int(sid) & 0xFFFFFFFF); rows = []
    for k in range(NBOOT + 1):
        B = A if k == 0 else A.iloc[np.sort(rng.integers(0, N, N))].reset_index(drop=True)
        Pg, eg, Mg = search(B)
        try:
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                P, a0, e, chi2 = refine(B, Pg, eg, Mg)
            ok = np.isfinite(P) and 1 < P < 1e5
        except Exception:
            ok = False
        rows.append(dict(rep=k, N=N, P_grid=Pg, P=P if ok else Pg, a0=a0 if ok else np.nan, e=e if ok else eg, chi2=chi2 if ok else np.nan, refined=ok))
    pd.DataFrame(rows).to_csv(out, index=False)
    print(f'{sid}: N={N}，原始数据 P={rows[0]["P"]:.2f} 天，a0={rows[0]["a0"]:.3f} mas；{time.time() - t0:.0f} 秒', flush=True)
