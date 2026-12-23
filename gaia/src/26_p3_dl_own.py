"""Phase 3 补：自己拟合轨道要用的逐次数据。
  天体测量解的源（视向速度否定 16、食双星 4、扫描角 3、偏心率 1）：EPOCH_ASTROMETRY、EPOCH_FLAGS_NSS
  SB1 解的源（无天体测量信号 3、伴星发光 1、食双星 1）和视向速度否定的 16 个：EPOCH_PARAMETERS_RVS_SINGLE
用法（在 gaia/ 下）：nice -n 19 .venv/bin/python -I src/26_p3_dl_own.py [--reverse]。已有的跳过；可反复重跑补下。
"""
import os, sys, time, zipfile
import pandas as pd
from astroquery.gaia import Gaia
c = pd.read_csv('data/bh_two_body_orbit.csv')
R = ['inconsistent with RV', 'eclipsing', 'too large scan angle signal', 'implausibly large eccentricity', 'no astrometric signal', 'luminous companion']
S = c[c.refute_reason.isin(R)]
jobs = []
for _, r in S.iterrows():
    sid = int(r.source_id)
    if r.solution_type == 'SB1': jobs.append((sid, 'EPOCH_PARAMETERS_RVS_SINGLE'))
    else: jobs += [(sid, 'EPOCH_ASTROMETRY'), (sid, 'EPOCH_FLAGS_NSS')]
    if r.refute_reason == 'inconsistent with RV': jobs.append((sid, 'EPOCH_PARAMETERS_RVS_SINGLE'))
if '--reverse' in sys.argv: jobs = jobs[::-1]   # 第二个进程从另一头下，避免撞车
for k, (sid, rt) in enumerate(jobs):
    out = f'data/p3/{sid}'; os.makedirs(out, exist_ok=True); dst = f'{out}/{rt}.xml'
    if os.path.exists(dst): continue
    for attempt in range(3):
        try:
            res = Gaia.load_data(ids=[sid], data_release='Gaia DR4', retrieval_type=rt, data_structure='DATAMODEL_GAIA', format='votable', dump_to_file=True)
            with zipfile.ZipFile(res[1]) as z:
                n = z.namelist(); assert len(n) == 1, n; open(dst, 'wb').write(z.read(n[0]))
            os.remove(res[1]); break
        except Exception as ex:
            print(f'  {sid} {rt} 第 {attempt + 1} 次失败：{type(ex).__name__}: {str(ex)[:60]}', flush=True); time.sleep(20)
    print(f'{k + 1}/{len(jobs)} {sid} {rt} {os.path.exists(dst)}', flush=True)
missing = [(s, t) for s, t in jobs if not os.path.exists(f'data/p3/{s}/{t}.xml')]
print(f'还缺 {len(missing)} 个文件', flush=True)
