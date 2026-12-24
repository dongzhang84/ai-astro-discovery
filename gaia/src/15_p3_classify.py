"""Phase 3 第 3 步：按 Gaia Collaboration, Mazeh et al. (2026) 附录 A 的标准，用我们的自助法分布分类，再和官方的判断比较。

用法（在 gaia/ 下）：.venv/bin/python -I src/15_p3_classify.py
标准：P 和 a0 的自助法分布，16% 和 84% 分位都在发表值 ± 3.5σ（发表误差）以内 → 可靠。
精修失败的重抽（14_p3_bootstrap.py 里 refined=False，P 只有网格值、a0 为空）不用，P 和 a0 用同一组样本。
发表值、误差和官方判断来自候选表 data/bh_two_body_orbit.csv（这一步才读）。
另记两个诊断量：自助法里 P 落在原始数据 P ±5% 内的比例（看多峰），以及 P 分布 16–84% 宽度与发表误差之比。
输出：results/p3/classify.csv、results/p3/classify.txt
"""
import glob, os
import numpy as np, pandas as pd

c = pd.read_csv('data/bh_two_body_orbit.csv').set_index('source_id')
rows = []
for f in sorted(glob.glob('results/p3/boot_*.csv')):
    sid = int(os.path.basename(f)[5:-4]); B = pd.read_csv(f); r = c.loc[sid]
    b = B[(B.rep > 0) & B.refined]; P0 = B.P.iloc[0]   # 精修失败的重抽从 P 和 a0 里一起去掉，两者用同一组样本
    pP = np.percentile(b.P, [16, 84]); pa = np.nanpercentile(b.a0, [16, 84])
    okP = all(abs(x - r.period) <= 3.5 * r.period_error for x in pP)
    oka = all(abs(x - r.semi_major_axis) <= 3.5 * r.semi_major_axis_error for x in pa)
    rows.append(dict(source_id=sid, name=r.gaia_black_hole_name if isinstance(r.gaia_black_hole_name, str) else '',
                     官方=('可靠' if r.confidence_level == 1 else '自助法否定' if r.refute_reason == 'bad bootstrap' else f'级别{r.confidence_level}'),
                     我们=('可靠' if okP and oka else '不可靠'), P发表=r.period, P误差=r.period_error, P原始=P0,
                     P16=pP[0], P84=pP[1], a0发表=r.semi_major_axis, a0误差=r.semi_major_axis_error, a016=pa[0], a084=pa[1],
                     P近原始比例=np.mean(abs(b.P / P0 - 1) < 0.05), P宽度比=(pP[1] - pP[0]) / 2 / r.period_error,
                     精修失败=int((~B[B.rep > 0].refined).sum()), N=int(B.N.iloc[0]), significance=r.significance))
T = pd.DataFrame(rows); T.to_csv('results/p3/classify.csv', index=False, float_format='%.6g')
cm = pd.crosstab(T.官方, T.我们, margins=True)
txt = (f'{len(T)} 个源\n混淆矩阵（行：官方，列：我们）：\n{cm.to_string()}\n\n'
       + T.groupby('官方')[['P近原始比例', 'P宽度比']].median().to_string(float_format=lambda v: f'{v:.2f}') + '\n\n分类不同的源：\n'
       + T[T.官方.map({'可靠': '可靠', '自助法否定': '不可靠'}) != T.我们].to_string(index=False, float_format=lambda v: f'{v:.4g}') + '\n')
open('results/p3/classify.txt', 'w').write(txt); print(txt)
