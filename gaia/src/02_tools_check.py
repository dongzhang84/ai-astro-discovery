"""Phase 0 第 2 步：检查工具能否读 DR4 逐次天体测量。

用法（在 gaia/ 下）：.venv/bin/python -I src/02_tools_check.py <临时目录>
做的事：
  1. 用 astroquery 匿名下载 BH3 的 EPOCH_ASTROMETRY 和 EPOCH_FLAGS_NSS（DataLink，DATAMODEL_GAIA），存到临时目录。
     这一步只为看格式；正式下载和登记在第 3 步（src/03_*）。
  2. 用 nsstools-dr4 按 EPOCH_FLAGS_NSS 把逐 CCD 的测量合并成逐次过境，复原官方解用的输入。
  3. 把合并后的数据交给 kepmodel 的 AstroModel：先拟合五个天体测量参数，再从一个任意的起始周期（1000 天，
     不是 BH3 的周期）加一个开普勒轨道，确认拟合能跑。这里的数值不作为结果。
  4. 把合并后的数据写成 Octofitter 的输入格式（<临时目录>/bh3_binned_for_octofitter.csv；扫描角由弧度转为度），
     再运行 julia --project=julia src/02_octofitter_check.jl <该文件>。
"""
import sys, os, time
import numpy as np, pandas as pd
from astroquery.gaia import Gaia
from nsstoolsdr4.astroproc import create_binned_epoch_astrometry, create_binned_epoch_astrometry_from_nss_flags
from kepmodel.astro import AstroModel
from spleaf import term

out = sys.argv[1]; os.makedirs(out, exist_ok=True)
SID = 4318465066420528000  # Gaia BH3
tab = {}
for rt in ['EPOCH_ASTROMETRY', 'EPOCH_FLAGS_NSS']:
    t0 = time.time()
    r = Gaia.load_data(ids=[SID], data_release='Gaia DR4', retrieval_type=rt, data_structure='DATAMODEL_GAIA', format='votable')
    tab[rt] = r[list(r)[0]][0].to_table().to_pandas()
    tab[rt].to_pickle(os.path.join(out, f'bh3_{rt}.pkl'))
    print(f'{rt}: {len(tab[rt])} 行，{time.time() - t0:.0f} 秒')
a, f = tab['EPOCH_ASTROMETRY'], tab['EPOCH_FLAGS_NSS']
print('EPOCH_FLAGS_NSS 中的解：', f[['solution_id', 'solution_type']].drop_duplicates().values.tolist(),
      '；天体测量用到的过境', int(f['al_used'].sum()), '，视向速度用到的', int(f['rv_used'].sum()))
print('按现行过滤条件合并：', len(create_binned_epoch_astrometry(a).time_jd), '次过境')
b = create_binned_epoch_astrometry_from_nss_flags(a, f)
o = np.argsort(np.asarray(b.time_jd))
t = np.asarray(b.time_jd)[o] - 2457936.0          # 参考历元 J2017.5 = JD 2457936.0
s, e = np.asarray(b.pos_al)[o], np.asarray(b.pos_al_err)[o]
psi, pf = np.asarray(b.scan_angle)[o], np.asarray(b.parallax_factor)[o]
print(f'按官方解的标记合并：{len(t)} 次过境，位置误差中位数 {np.median(e):.3f} mas')
m = AstroModel(t, s, np.cos(psi), np.sin(psi), err=term.Error(e))   # kepmodel 约定 s = cosψ·Δδ + sinψ·Δα*
m.add_lin(np.sin(psi), 'ra'); m.add_lin(np.cos(psi), 'dec')
m.add_lin(np.sin(psi) * t / 365.25, 'pmra'); m.add_lin(np.cos(psi) * t / 365.25, 'pmdec'); m.add_lin(pf, 'plx')
m.fit_lin(); c0 = m.chi2()
print(f'kepmodel 五参数拟合：残差均方根 {np.std(m.residuals()):.2f} mas')
m.add_keplerian_from_period(1000.0); m.fit()
print(f'kepmodel 加开普勒轨道（起始周期 1000 天）：拟合能跑，chi2 下降 {c0 / m.chi2():.0f} 倍')

d = pd.DataFrame({'transit_id': np.asarray(b.transit_id)[o], 'epoch': np.asarray(b.time_jd)[o] - 2400000.5,
                  'scan_pos_angle': np.degrees(psi), 'parallax_factor_al': pf, 'centroid_pos_al': s, 'centroid_pos_error_al': e,
                  'ra0': np.asarray(b.ra0)[o], 'dec0': np.asarray(b.dec0)[o]})
d.to_csv(os.path.join(out, 'bh3_binned_for_octofitter.csv'), index=False)
print('写出 Octofitter 输入：', os.path.join(out, 'bh3_binned_for_octofitter.csv'))
