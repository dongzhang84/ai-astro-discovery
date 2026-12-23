"""Phase 0 第 3 步：检查 BH3 的逐次数据，整理成 Phase 1 的输入表。不读 data/bh3/answer/。

用法（在 gaia/ 下）：.venv/bin/python -I src/03_bh3_inputs.py
输入：data/bh3/EPOCH_ASTROMETRY.xml、EPOCH_FLAGS_NSS.xml、EPOCH_PARAMETERS_RVS_SINGLE.xml（src/03_bh3_download.py 下载）
输出：
  results/03_bh3_astrometry.csv  nsstools-dr4 按官方解标记合并的逐次过境天体测量（52 行）
  results/03_bh3_astrometry_current_filters.csv  按 nsstools 现行过滤条件合并（对照）
  results/03_bh3_rv.csv          Gaia RVS 逐次视向速度（全部 17 行，含官方是否采用的标记）
  results/figs/03_bh3_data.png   原始数据随时间（不画任何轨道）
"""
import numpy as np, pandas as pd
from astropy.table import Table
from nsstoolsdr4.astroproc import create_binned_epoch_astrometry, create_binned_epoch_astrometry_from_nss_flags
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.sans-serif'] = ['Arial Unicode MS', 'STHeiti']

D = 'data/bh3'
a = Table.read(f'{D}/EPOCH_ASTROMETRY.xml'); a = pd.DataFrame({c: (list(a[c]) if a[c].dtype == object or a[c].ndim > 1 else a[c]) for c in a.colnames})
f = Table.read(f'{D}/EPOCH_FLAGS_NSS.xml'); f = pd.DataFrame({c: (list(f[c]) if f[c].dtype == object or f[c].ndim > 1 else f[c]) for c in f.colnames})
rv = Table.read(f'{D}/EPOCH_PARAMETERS_RVS_SINGLE.xml').to_pandas()

print('EPOCH_ASTROMETRY：', len(a), '次过境；EPOCH_FLAGS_NSS：', len(f), '行，解', f['solution_type'].unique().tolist(),
      '，天体测量用', int(f.al_used.sum()), '，视向速度用', int(f.rv_used.sum()))

def table(b, o=None):
    d = pd.DataFrame({'transit_id': b.transit_id, 'time_jd': b.time_jd, 'pos_al_mas': b.pos_al, 'pos_al_err_mas': b.pos_al_err,
                      'scan_angle_rad': np.asarray(b.scan_angle, float), 'parallax_factor_al': b.parallax_factor,
                      'ra0_deg': b.ra0, 'dec0_deg': b.dec0})
    return d.sort_values('time_jd').reset_index(drop=True)
ast = table(create_binned_epoch_astrometry_from_nss_flags(a, f))
cur = table(create_binned_epoch_astrometry(a))
ast.to_csv('results/03_bh3_astrometry.csv', index=False); cur.to_csv('results/03_bh3_astrometry_current_filters.csv', index=False)
print(f'天体测量（官方标记）：{len(ast)} 点，JD {ast.time_jd.min():.1f}–{ast.time_jd.max():.1f}（跨度 {ast.time_jd.max() - ast.time_jd.min():.0f} 天），'
      f'误差中位数 {ast.pos_al_err_mas.median():.3f} mas；现行过滤条件：{len(cur)} 点，共同 {len(set(ast.transit_id) & set(cur.transit_id))} 点')

used_rv = set(f.loc[f.rv_used.astype(bool), 'transit_id'])
r = pd.DataFrame({'transit_id': rv.transit_id, 'time_jd': rv.obs_time_rv + 2455197.5, 'rv_kms': rv.radial_velocity,
                  'rv_err_kms': rv.radial_velocity_error, 'rv_validity_flag': rv.rv_validity_flag, 'rv_invalid_reason': rv.rv_invalid_reason,
                  'outlier_status': rv.outlier_status, 'rv_systematic_corr_kms': rv.rv_systematic_corr,
                  'used_by_nss': rv.transit_id.isin(used_rv)}).sort_values('time_jd').reset_index(drop=True)
r.to_csv('results/03_bh3_rv.csv', index=False)
print(f'视向速度：{len(r)} 次，有效 {int(r.rv_validity_flag.sum())}，官方采用 {int(r.used_by_nss.sum())}，'
      f'JD {r.time_jd.min():.1f}–{r.time_jd.max():.1f}（跨度 {r.time_jd.max() - r.time_jd.min():.0f} 天），'
      f'RV {r.rv_kms.min():.1f} 到 {r.rv_kms.max():.1f} km/s，误差中位数 {r.rv_err_kms.median():.2f} km/s')
print('标记里视向速度的过境都在 RV 表中：', used_rv <= set(r.transit_id))

fig, ax = plt.subplots(2, 1, figsize=(7, 5.5), sharex=True)
yr = lambda jd: 2000 + (jd - 2451545.0) / 365.25
ax[0].errorbar(yr(ast.time_jd), ast.pos_al_mas, ast.pos_al_err_mas, fmt='o', ms=3, label='官方标记 52 次过境')
ax[0].set_ylabel('沿扫描位置 (mas)')
ax[0].set_title('Gaia BH3 逐次数据（未扣除视差、自行，未画轨道）', fontsize=10)
ax[1].errorbar(yr(r.time_jd), r.rv_kms, r.rv_err_kms, fmt='o', ms=3)
ax[1].set_ylabel('视向速度 (km/s)'); ax[1].set_xlabel('年')
for x in ax: x.grid(alpha=.3)
fig.tight_layout(); fig.savefig('results/figs/03_bh3_data.png', dpi=130)
