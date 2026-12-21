# AI Astro Discovery

**不给方法，不给答案，断网：Claude Opus 5.5 从三小块 NASA TESS 图像里，自己找到了一颗上个月才公布的矮行星候选天体。随后只凭自己算出的轨道，又在十年前的 Pan-STARRS 旧数据里把它找了回来。AI 总共用时 1 小时 48 分，约 4.5 美元。**

*In English: given three small patches of TESS images, no method, no network and no word on whether anything was there, isolated Claude Opus 5.5 sessions found the dwarf-planet candidate TESS TNO-2, derived its orbit, and recovered it in 2010–2014 Pan-STARRS1 data. AI time: 1 h 48 min, about $4.5 at API prices. The patches were chosen by us and contain the object; the AI did not choose where to look. Records are in Chinese; code and results are in this repository.*

![三个扇区的叠加图像，中间的亮点就是它](tno2/l1/a/results/figs/main_candidate_stamps.png)

*每行一个 TESS 扇区。最左是沿它的路径叠加全部图像，中间的亮点就是这颗天体；第二格是反方向的对照，什么都没有；其余是分成六段时间的叠加。（图来自给了方法的那次盲搜。）*

## 这颗天体

TESS TNO-2（2010 WD81）离太阳约 57 au，比海王星远近一倍，直径估计 520–1300 公里。2026 年 11 月由两方各自找到：

- MIT 的 Te Han 等人，系统搜索 TESS 八年的图像（[arXiv:2611.18452](https://arxiv.org/abs/2611.18452)）。
- 多伦多大学的 Nolan Koblischke，让 Claude Fable 5.2 主导搜索，不到 5 小时找到（[文章](https://www.anthropic.com/research/new-dwarf-planet-hidden-in-public-data)）。

我们不是发现者。这里做的是**复现**：换一个模型，把答案藏起来，看 AI 能不能再做到一次。

## 结果

| | 给了论文方法 | 没给方法 | 再加旧数据 | MIT 论文 |
| --- | --- | --- | --- | --- |
| 找到它 | 是 | 是 | 14 个晚上，25 次 | |
| 错报的天体 | 0 | 0 | | |
| AI 用时 | 26 分 | 77 分 | 再 31 分 | |
| 费用（API 价） | $2.07 | $2.84 | $1.70 | |
| 半长轴 a (au) | 63 ± 2 | 62.6 ± 1.0 | 62.637 ± 0.009 | 62.645 ± 0.020 |
| 偏心率 e | 0.45 ± 0.03 | 0.447 ± 0.015 | 0.4509 ± 0.0001 | 0.4511 ± 0.0002 |
| 倾角 i | 16.40° | 16.399° | 16.4004° | 16.4004° |

## 怎样防止 AI 偷看答案

- 每次都是全新的会话，不带记忆，命令在沙箱里运行，读不到本仓库。
- 盲搜时断网；查旧数据时只放行 Pan-STARRS 的两个数据网站，不能查小行星中心和 JPL。
- 图像的中心随机挪开；任务说明写的是"可能有，也可能没有"。
- Opus 5.5 的知识截止在 2026 年 6 月，早于公布时间。
- 跑完逐条检查全部操作。

## 这不能说明什么

- **天区是我们挑的**，三小块（各约 1.1° 见方）都含有它。AI 没有做"去哪里找"这一步，所以用时不能和 Koblischke 的 5 小时直接比。
- **AI 没有从零发明方法。** 沿路径叠加图像是已有几十年的办法，训练时很可能见过。
- 每种条件只跑了一次。
- 我们测到的亮度比论文高约 10–40%，原因没有查清。
- 旧数据里我们比论文多出 11 个晚上，原因也还不清楚，欢迎核对。

## 从哪里看起

| 想看 | 文件 |
| --- | --- |
| AI 收到的任务原文 | [给方法](tno2/l1/a/TASK.md)、[不给方法](tno2/l1/c/TASK.md)、[查旧数据](tno2/l2/TASK.md) |
| AI 自己写的报告 | [给方法](tno2/l1/a/results/report.md)、[不给方法](tno2/l1/c/results/report.md)、[查旧数据](tno2/l2/results/report.md) |
| 旧数据里的每一次探测 | [detections.csv](tno2/l2/results/detections.csv) |
| 每一步的工作记录 | [tno2/notes](tno2/notes/README.md) |
| AI 犯过的错、人工介入 | [ai-logs](ai-logs/) |
| 真实用时 | [用时](tno2/notes/用时.md) |
| 计划和进度 | [proposal](docs/proposal_v1.md) |

盲搜的代码在 `tno2/l1/a/src`、`tno2/l1/c/src` 和 `tno2/l2/src`，都是 AI 在会话里写的。准备数据和隔离会话的脚本在 `tno2/src`。图像数据不在仓库里，可用 `tno2/src/make_blind.py` 从 MAST 重新下载。

## 接下来

1. 让 AI 自己决定去天上哪里找。
2. 搜索整块探测器，看能找出几个。
3. 之后转向 Gaia DR4 的黑洞双星，见 [proposal](docs/proposal_v1.md)。

## 数据和致谢

TESS 和 Pan-STARRS1 数据来自 MAST，恒星表来自 Gaia DR3。本仓库由 Dong Zhang 与 Claude Code（Opus 5.5）完成。
