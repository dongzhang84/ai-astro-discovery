"""从 Gaia DR4 批量下载库（CDN，VOParquet）取个别源的逐次数据，绕开不稳的 DataLink。只读需要的行组，不下整个文件。
用法（在 gaia/ 下）：nice -n 19 .venv/bin/python -I src/28_p3_bulk_fetch.py 产品 source_id [source_id ...]
  产品：ea = Golden_sample/EpochAstrometryGoldenSample（只有 G<16 的源），fl = Non-single_stars/NssEpochFlags，
        rv = Spectroscopy/RvsEpochParametersSingle
定位：source_id >> 35 是 HEALPix 12 级嵌套像素号；目录 region=<底面十六进制><四叉树各级数字>。
  在该 region 的文件里按文件尾的 source_id 最小/最大值二分查找，只读含目标源的行组，再按 source_id 筛选。
  文件清单：data/p3/bulk_index/<产品>_sizes.txt（库里的 _data_file_sizes.txt）。
输出：data/p3/<source_id>/bulk_<产品>.parquet（已有的跳过）
"""
import os, sys, time
import numpy as np, fsspec, pyarrow.parquet as pq, pyarrow.compute as pc
B = 'https://gaia-dr4.eu-1.cdn77-storage.com/Gaia/gdr4/'
PROD = {'ea': 'Golden_sample/EpochAstrometryGoldenSample', 'fl': 'Non-single_stars/NssEpochFlags', 'rv': 'Spectroscopy/RvsEpochParametersSingle'}
key = sys.argv[1]; prod = PROD[key]; name = prod.split('/')[-1]
files = [l.split('\t')[0][2:] for l in open(f'data/p3/bulk_index/{name}_sizes.txt') if l.strip()]
byreg = {}
for f in files: byreg.setdefault(f.split('/')[1].split('=')[1], []).append(f)
for r in byreg: byreg[r].sort()
fs = fsspec.filesystem('http')
def region_of(sid):
    hp = sid >> 35; face, within = divmod(hp, 4 ** 12)
    digits = np.base_repr(within, 4).zfill(12); path = format(face, 'X') + digits
    m = [r for r in byreg if path.startswith(r)]; assert len(m) == 1, (sid, path, m); return m[0]
def rg_range(md):
    i = md.schema.to_arrow_schema().get_field_index('source_id')
    return [(md.row_group(k).column(i).statistics.min, md.row_group(k).column(i).statistics.max) for k in range(md.num_row_groups)]
for sid in map(int, sys.argv[2:]):
    out = f'data/p3/{sid}/bulk_{key}.parquet'
    if os.path.exists(out): continue
    t0 = time.time(); fl = byreg[region_of(sid)]; lo, hi = 0, len(fl) - 1; hit = None; nread = 0
    while lo <= hi:                                   # 二分查找：文件按 source_id 排序
        mid = (lo + hi) // 2
        with fs.open(B + prod + '/' + fl[mid], block_size=2 ** 16) as f:
            md = pq.ParquetFile(f).metadata; rr = rg_range(md); nread += 1
        if sid < rr[0][0]: hi = mid - 1
        elif sid > rr[-1][1]: lo = mid + 1
        else: hit = (fl[mid], [k for k, (a, b) in enumerate(rr) if a <= sid <= b]); break
    if hit is None: print(f'{sid} {key}: 没有（不在该产品里）', flush=True); continue
    with fs.open(B + prod + '/' + hit[0], block_size=2 ** 22) as f:
        t = pq.ParquetFile(f).read_row_groups(hit[1])
    t = t.filter(pc.equal(t['source_id'], sid))
    os.makedirs(f'data/p3/{sid}', exist_ok=True); pq.write_table(t, out)
    print(f'{sid} {key}: {t.num_rows} 行，{hit[0].split("/")[-1]} 行组 {hit[1]}，读了 {nread} 个文件尾，{time.time() - t0:.0f} 秒', flush=True)
