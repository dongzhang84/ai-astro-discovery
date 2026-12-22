# AI Astro Discovery

**不给方法，不给答案，断网：Claude Opus 5.5 从三小块 NASA TESS 图像里，自己找到了一颗上个月才公布的矮行星候选天体。随后只凭自己算出的轨道，又在十年前的 Pan-STARRS 旧数据里把它找了回来。AI 总共用时 1 小时 48 分，约 4.5 美元。最后给它一整块 TESS 探测器（12° × 12°），不说里面有什么，它用 3 小时 15 分把 TESS 能看到的已知天体全部找了出来，没有报一个假的。**

*In English: given three small patches of TESS images, no method, no network and no word on whether anything was there, isolated Claude Opus 5.5 sessions found the dwarf-planet candidate TESS TNO-2, derived its orbit, and recovered it in 2010–2014 Pan-STARRS1 data. AI time: 1 h 48 min, about $4.5 at API prices. Given a whole TESS detector (12° × 12°) with no hint of its contents, a fresh session found all four known objects brighter than V ≈ 21.5 and reported no false ones, in 3 h 15 min ($7.92). We chose the patches and the detector; the AI did not choose where to look. The full English write-up is [tno2/README.md](tno2/README.md). Records are in Chinese; code and results are in this repository.*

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
| 半长轴 a (au) | 63 ± 2 | 62.6 ± 1.0 | 62.64 ± 0.04 | 62.645 ± 0.020 |
| 偏心率 e | 0.45 ± 0.03 | 0.447 ± 0.015 | 0.4509 ± 0.0006 | 0.4511 ± 0.0002 |
| 倾角 i | 16.40° | 16.399° | 16.4004° | 16.4004° |

加旧数据一栏的误差是 [Codex 审查](tno2/notes/codex_review.md)后修正的（[修正记录](tno2/notes/09-codex-fixes.md)）。AI 第一遍报的是 62.637 ± 0.009，误差偏小，但数值本身没错。

**整块探测器**（第 19 扇区，相机 1，CCD 4，1155 张图，不给方法）

| AI 的编号 | 对上的已知天体 | 亮度 V | AI 算的距离 | 真实距离 |
| --- | --- | --- | --- | --- |
| A | 2003 VS2 | 19.6 | 31–39 au | 35.7 au |
| B | Chaos | 20.8 | 37–59 au | 40.3 au |
| C | TNO-2 | 21.3 | 54–64 au（若轨道正常） | 56.9 au |
| p1（"可能"） | 2018 RW137 | 21.5 | — | 33.2 au |

漏掉的 4 个：1 个在它排除的散射光角落，1 个贴着边缘、比它测出的极限暗，2 个太暗（V≈22.3）。AI 自己测出 V≈21.5 时能找到一半，和实际一致。用时 3 小时 15 分，7.92 美元。

![整块探测器：已知天体的轨迹和 AI 找到的位置](tno2/figs/l3_ccd_map.png)

*整块探测器。绿色是 AI 找到的已知天体，红色是漏掉的，蓝圈是 AI 报的位置，橙框是 AI 因散射光排除的角落。*

## 怎样防止 AI 偷看答案

- 每次都是全新的会话，不带记忆，命令在沙箱里运行，读不到本仓库。
- 盲搜时断网；查旧数据时只放行 Pan-STARRS 的两个数据网站，不能查小行星中心和 JPL。
- 图像的中心随机挪开；任务说明写的是"可能有，也可能没有"。
- Opus 5.5 的知识截止在 2026 年 6 月，早于公布时间。
- 跑完逐条检查全部操作。

## 这不能说明什么

- **天区是我们挑的**，三小块（各约 1.1° 见方）都含有它；整块探测器也是我们挑的、已知天体最多的一块。AI 没有做"去哪里找"这一步，所以用时不能和 Koblischke 的 5 小时直接比。
- **没有发现新天体。** 整块探测器这片天 MIT 已经搜过，这一步只说明它能找全、不报假的。
- **AI 没有从零发明方法。** 沿路径叠加图像是已有几十年的办法，训练时很可能见过。
- 每种条件只跑了一次。
- 我们测到的亮度比论文高约 10–40%，原因没有查清。
- 旧数据里我们比论文多出 11 个晚上，原因也还不清楚，欢迎核对。

## 从哪里看起

| 想看 | 文件 |
| --- | --- |
| 完整的英文说明 | [tno2/README.md](tno2/README.md) |
| AI 收到的任务原文 | [给方法](tno2/l1/a/TASK.md)、[不给方法](tno2/l1/c/TASK.md)、[查旧数据](tno2/l2/TASK.md)、[整块探测器](tno2/l3/TASK.md) |
| AI 自己写的报告 | [给方法](tno2/l1/a/results/report.md)、[不给方法](tno2/l1/c/results/report.md)、[查旧数据](tno2/l2/results/report.md)、[整块探测器](tno2/l3/results/report.md) |
| 旧数据里的每一次探测 | [detections.csv](tno2/l2/results/detections.csv) |
| 每一步的工作记录 | [tno2/notes](tno2/notes/README.md) |
| AI 犯过的错、人工介入 | [ai-logs](ai-logs/) |
| 真实用时 | [用时](tno2/notes/用时.md) |
| 计划和进度 | [proposal](docs/proposal_v1.md) |
| 第一次公开的版本（未修正） | [tno2/archived](tno2/archived/) |

盲搜的代码在 `tno2/l1/a/src`、`tno2/l1/c/src`、`tno2/l2/src` 和 `tno2/l3/src`，都是 AI 在会话里写的。准备数据和隔离会话的脚本在 `tno2/src`。图像数据不在仓库里，可用 `tno2/src/make_blind.py` 和 `tno2/src/l3_fetch.py` 从 MAST 重新下载。

## 接下来

TNO-2 的复现到此结束，不再继续在 TESS 里找新天体。下一步转向 Gaia DR4 的黑洞双星，见 [proposal](docs/proposal_v1.md)。

## 数据和致谢

TESS 和 Pan-STARRS1 数据来自 MAST，恒星表来自 Gaia DR3。本仓库由 Dong Zhang 与 Claude Code（Opus 5.5）完成。
