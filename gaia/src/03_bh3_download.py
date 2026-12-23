"""Phase 0 第 3 步：下载 Gaia BH3（DR4 4318465066420528000）的逐次数据。

用法（在 gaia/ 下）：.venv/bin/python -I src/03_bh3_download.py
输出（data/bh3/，原始文件，不改动）：
  EPOCH_ASTROMETRY.xml          逐次天体测量（每行一次过境，逐 CCD 的数组），DataLink，DATAMODEL_GAIA
  EPOCH_FLAGS_NSS.xml           官方 NSS 解用了哪些过境、CCD、视向速度
  EPOCH_PARAMETERS_RVS_SINGLE.xml  Gaia RVS 逐次视向速度
  gaia_source.csv               gaiadr4.gaia_source 中 BH3 的一行（位置、视差、星等等）
  answer/nss_two_body_orbit.csv 官方的 NSS 轨道解：答案，Phase 1 拟合时不读
DataLink 用 astroquery 匿名下载；TAP 用 curl（这台 Mac 上 Python 的 ssl 不认 ESA 的证书链）。
"""
import os, time, zipfile, subprocess
from astroquery.gaia import Gaia

SID = 4318465066420528000
OUT = 'data/bh3'; os.makedirs(f'{OUT}/answer', exist_ok=True)
TAP = 'https://gea.esac.esa.int/tap-server/tap/sync'

def tap(q, path):
    r = subprocess.run(['curl', '-sS', '-f', '-m', '300', TAP, '--data-urlencode', 'REQUEST=doQuery', '--data-urlencode', 'LANG=ADQL',
                        '--data-urlencode', 'FORMAT=csv', '--data-urlencode', f'QUERY={q}'], capture_output=True, text=True, check=True)
    open(path, 'w').write(r.stdout); print(f'{path}: {r.stdout.count(chr(10)) - 1} 行')

for rt in ['EPOCH_ASTROMETRY', 'EPOCH_FLAGS_NSS', 'EPOCH_PARAMETERS_RVS_SINGLE']:
    t0 = time.time()
    # astroquery 0.4.12 的 output_file 已废弃：文件写到当前目录，名字带时间戳，路径由返回值给出
    _, zpath = Gaia.load_data(ids=[SID], data_release='Gaia DR4', retrieval_type=rt, data_structure='DATAMODEL_GAIA',
                              format='votable', dump_to_file=True)
    with zipfile.ZipFile(zpath) as z:
        names = z.namelist(); assert len(names) == 1, names
        open(f'{OUT}/{rt}.xml', 'wb').write(z.read(names[0]))
    os.remove(zpath)
    print(f'{OUT}/{rt}.xml（原名 {names[0]}），{time.time() - t0:.0f} 秒')

tap(f'SELECT * FROM gaiadr4.gaia_source WHERE source_id = {SID}', f'{OUT}/gaia_source.csv')
tap(f'SELECT * FROM gaiadr4.nss_two_body_orbit WHERE source_id = {SID}', f'{OUT}/answer/nss_two_body_orbit.csv')

# 对照数据：Gaia Collaboration, Panuzzo et al. (2024) 发表的 BH3 预发布逐次数据（VizieR J/A+A/686/L2，表 B.1 天体测量、B.2 视向速度）。
# 2026-12-23 CDS 主站不可用，从哈佛镜像下载。
os.makedirs(f'{OUT}/prerelease_2024', exist_ok=True)
subprocess.run(['curl', '-sS', '-f', '-m', '300', '-o', f'{OUT}/prerelease_2024/vizier_J_A+A_686_L2.xml',
                'https://vizier.cfa.harvard.edu/viz-bin/votable?-source=J/A%2BA/686/L2&-out.max=unlimited&-out.all'], check=True)
print(f'{OUT}/prerelease_2024/vizier_J_A+A_686_L2.xml')
