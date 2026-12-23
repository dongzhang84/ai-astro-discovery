"""Phase 3 第 1 步：下载自助法检验要用的逐次天体测量和官方标记（只有 Orbital 解，不要视向速度）。

用法（在 gaia/ 下）：nice -n 19 .venv/bin/python -I src/13_p3_download.py
源：候选表（data/bh_two_body_orbit.csv）中 refute_reason = 'bad bootstrap' 的 41 个，和 confidence_level = 1 的 Orbital 解 18 个（对照）。
输出 data/p3/<source_id>/EPOCH_ASTROMETRY.xml、EPOCH_FLAGS_NSS.xml。已有的跳过；Phase 2 已下载的直接复制。网络为主。
"""
import os, time, zipfile, shutil
import pandas as pd
from astroquery.gaia import Gaia

c = pd.read_csv('data/bh_two_body_orbit.csv')
sel = c[(c.refute_reason == 'bad bootstrap') | ((c.confidence_level == 1) & (c.solution_type == 'Orbital'))]
p2 = {int(r.source_id): r.gaia_black_hole_name.replace('Gaia-', '') for _, r in c.dropna(subset=['gaia_black_hole_name']).iterrows()}
print(f'{len(sel)} 个源', flush=True)
for k, sid in enumerate(sel.source_id.astype('int64')):
    out = f'data/p3/{sid}'; os.makedirs(out, exist_ok=True)
    for rt in ['EPOCH_ASTROMETRY', 'EPOCH_FLAGS_NSS']:
        dst = f'{out}/{rt}.xml'
        if os.path.exists(dst): continue
        if sid in p2 and os.path.exists(f'data/p2/{p2[sid]}/{rt}.xml'):
            shutil.copy(f'data/p2/{p2[sid]}/{rt}.xml', dst); continue
        for attempt in range(3):
            try:
                t0 = time.time()
                _, zpath = Gaia.load_data(ids=[int(sid)], data_release='Gaia DR4', retrieval_type=rt, data_structure='DATAMODEL_GAIA',
                                          format='votable', dump_to_file=True)
                with zipfile.ZipFile(zpath) as z:
                    names = z.namelist(); assert len(names) == 1
                    open(dst, 'wb').write(z.read(names[0]))
                os.remove(zpath); break
            except Exception as ex:
                print(f'  {sid} {rt} 第 {attempt + 1} 次失败：{type(ex).__name__}', flush=True); time.sleep(30)
    print(f'{k + 1}/{len(sel)} {sid} 完成', flush=True)
