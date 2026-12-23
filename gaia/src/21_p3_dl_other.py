"""Phase 3：下载另外两类否定理由要用的逐次数据。
  没有天体测量信号（3 个 SB1）、伴星发光（1 个 SB1）：EPOCH_ASTROMETRY
  食双星（5 个）：EPOCH_PHOTOMETRY
用法（在 gaia/ 下）：nice -n 19 .venv/bin/python -I src/21_p3_dl_other.py。输出 data/p3/<source_id>/<类型>.xml，已有的跳过。
"""
import os, time, zipfile
import pandas as pd
from astroquery.gaia import Gaia
c = pd.read_csv('data/bh_two_body_orbit.csv')
jobs = [(s, 'EPOCH_ASTROMETRY') for s in c[c.refute_reason == 'no astrometric signal'].source_id] + \
       [(s, 'EPOCH_PHOTOMETRY') for s in c[c.refute_reason == 'eclipsing'].source_id] + \
       [(s, 'EPOCH_ASTROMETRY') for s in c[c.refute_reason == 'luminous companion'].source_id]
for k, (sid, rt) in enumerate(jobs):
    out = f'data/p3/{sid}'; os.makedirs(out, exist_ok=True); dst = f'{out}/{rt}.xml'
    if os.path.exists(dst): continue
    for attempt in range(5):
        try:
            res = Gaia.load_data(ids=[int(sid)], data_release='Gaia DR4', retrieval_type=rt, data_structure='DATAMODEL_GAIA', format='votable', dump_to_file=True)
            with zipfile.ZipFile(res[1]) as z:
                n = z.namelist(); assert len(n) == 1, n; open(dst, 'wb').write(z.read(n[0]))
            os.remove(res[1]); break
        except Exception as ex:
            print(f'  {sid} {rt} 第 {attempt + 1} 次失败：{type(ex).__name__}: {str(ex)[:80]}', flush=True); time.sleep(30)
    print(f'{k + 1}/{len(jobs)} {sid} {rt} {os.path.exists(dst)}', flush=True)
