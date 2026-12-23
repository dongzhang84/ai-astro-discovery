"""Phase 2 第 1 步：下载 Phase 2 各源的逐次数据（做法同 src/03_bh3_download.py）。

用法（在 gaia/ 下）：.venv/bin/python -I src/10_p2_download.py [名字 ...]   默认全部 6 个
源（名字来自 data/bh_two_body_orbit.csv 的 gaia_black_hole_name，只用来查 source_id）：
  BH1、BH2（proposal 点名）；BH12、BH26（AstroSpectroSB1）；BH22（Orbital，短周期）；BH6（Orbital，长周期）
输出 data/p2/<名字>/：EPOCH_ASTROMETRY.xml、EPOCH_FLAGS_NSS.xml、EPOCH_PARAMETERS_RVS_SINGLE.xml（没有就不存）、gaia_source.csv、
  answer/nss_two_body_orbit.csv（答案，拟合不读）。网络为主，几乎不占 CPU。
"""
import os, sys, time, zipfile, subprocess
import pandas as pd
from astroquery.gaia import Gaia

NAMES = sys.argv[1:] or ['BH1', 'BH2', 'BH12', 'BH26', 'BH22', 'BH6']
TAP = 'https://gea.esac.esa.int/tap-server/tap/sync'
cand = pd.read_csv('data/bh_two_body_orbit.csv')

def tap(q, path):
    if os.path.exists(path) and os.path.getsize(path) > 50:
        print(f'  {path} 已有，跳过'); return
    r = subprocess.run(['curl', '-sS', '-f', '-m', '300', TAP, '--data-urlencode', 'REQUEST=doQuery', '--data-urlencode', 'LANG=ADQL',
                        '--data-urlencode', 'FORMAT=csv', '--data-urlencode', f'QUERY={q}'], capture_output=True, text=True)
    if r.returncode != 0:
        print(f'  {path}：TAP 失败（curl {r.returncode}），之后重跑补上', flush=True); return
    open(path, 'w').write(r.stdout); print(f'  {path}: {r.stdout.count(chr(10)) - 1} 行', flush=True)

for name in NAMES:
    sid = int(cand.loc[cand.gaia_black_hole_name == f'Gaia-{name}', 'source_id'].iloc[0])
    out = f'data/p2/{name}'; os.makedirs(f'{out}/answer', exist_ok=True)
    print(f'{name}：source_id {sid}', flush=True)
    for rt in ['EPOCH_ASTROMETRY', 'EPOCH_FLAGS_NSS', 'EPOCH_PARAMETERS_RVS_SINGLE']:
        if os.path.exists(f'{out}/{rt}.xml'):
            print(f'  {rt} 已有，跳过'); continue
        t0 = time.time()
        try:
            _, zpath = Gaia.load_data(ids=[sid], data_release='Gaia DR4', retrieval_type=rt, data_structure='DATAMODEL_GAIA',
                                      format='votable', dump_to_file=True)
        except Exception as ex:
            print(f'  {rt}：没有或失败（{type(ex).__name__}: {str(ex)[:80]}）', flush=True); continue
        if not zpath or not os.path.exists(zpath):
            print(f'  {rt}：没有数据', flush=True); continue
        with zipfile.ZipFile(zpath) as z:
            names = z.namelist(); assert len(names) == 1, names
            open(f'{out}/{rt}.xml', 'wb').write(z.read(names[0]))
        os.remove(zpath); print(f'  {rt}：{time.time() - t0:.0f} 秒', flush=True)
    # 2026-12-23 凌晨档案不稳定，SELECT * 查 gaia_source 反复失败（HTTP 错误），只取需要的列
    tap(f'SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, phot_g_mean_mag, bp_rp, ruwe, tentative_parallax_bias '
        f'FROM gaiadr4.gaia_source WHERE source_id = {sid}', f'{out}/gaia_source.csv')
    cols = ('solution_id, source_id, solution_type, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, period, period_error, '
            't_periastron, t_periastron_error, eccentricity, eccentricity_error, inclination, inclination_error, arg_periastron, arg_periastron_error, '
            'pos_ascending_node, pos_ascending_node_error, semi_major_axis, semi_major_axis_error, center_of_mass_velocity, center_of_mass_velocity_error, '
            'semi_amplitude_primary, semi_amplitude_primary_error, astrometric_jitter, rv_n_good_obs_primary, astrometric_n_good_obs_al, significance')
    tap(f'SELECT {cols} FROM gaiadr4.nss_two_body_orbit WHERE source_id = {sid}', f'{out}/answer/nss_two_body_orbit.csv')
