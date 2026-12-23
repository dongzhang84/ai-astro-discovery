# Gaia DR4 暗黑洞复现

目标：用 Gaia DR4 公开数据，独立复现官方找到的双星中的暗黑洞，再看官方没做到的地方。总计划和阶段划分见 [proposal](../docs/proposal_v1.md)；具体做法、公式和每一步的结果写在 LaTeX 工作文档 [`latex/gaia_calc.pdf`](latex/gaia_calc.pdf)（中文，xelatex；源文件 `latex/gaia_calc.tex`，照 classical_particles 的 `calc_numerical.tex`），一个阶段一章。这里只放进度。记录用中文，要公开时再改英文。

主要参考文献：Gaia Collaboration, Mazeh et al. (2026)，*Gaia Data Release 4: Dormant black holes discovered in binaries*，A&A 已接收，arXiv [2612.04279](https://arxiv.org/abs/2612.04279)（本地 `refs/2612.04279v1.pdf`，不进 git）。工作文档的文献库在 `latex/refs.bib`。

## 文件夹

| 路径 | 内容 | 进 git |
| --- | --- | --- |
| `README.md` | 入口和进度 | 是 |
| `latex/` | 工作文档 `gaia_calc.tex` 和 PDF（编译：`cd latex && latexmk -xelatex gaia_calc.tex`） | 源文件和 PDF 进，中间文件不进 |
| `DATA.md` | 数据清单：每份数据的来源、下载方法、存放位置、大小 | 是 |
| `notes/用时.md` | 每步用时 | 是 |
| `src/` | 脚本，编号和步骤对应 | 是 |
| `results/` | 小的结果表和图 | 是 |
| `requirements.txt` | 环境 `gaia/.venv` 的包版本 | 是 |
| `julia/` | Julia 环境（Octofitter）：`Project.toml`、`Manifest.toml` | 是 |
| `ext/` | 外部代码（官方 nsstools-dr4 的克隆） | 否 |
| `data/` | 下载的数据。小文件进 git；大文件放 `data/large/`，不进 git，按 `DATA.md` 重新下载 | 小的进 |

## Phase 0：熟悉 DR4 数据，搭环境

验收标准（proposal）：能用 TAP 和 DataLink 取到 BH3 的逐次天体测量和逐次视向速度。

| 步 | 内容 | 状态 |
| --- | --- | --- |
| 1 | 读论文，核对 126 条记录的分类和档案表名 | 完成（2026-12-22），工作文档 2.1 节 |
| 2 | 装 astroquery 和一两个轨道拟合工具（orvara、Octofitter、kepmodel 中选），确认支持 DR4 逐次数据格式 | 完成（2026-12-22）：astroquery、官方 nsstools-dr4、kepmodel、Octofitter（Julia）。工作文档 2.2 节 |
| 3 | 下载 BH3 的逐次天体测量和视向速度 | 完成（2026-12-23）：52 次过境、17 次视向速度，整理成 Phase 1 输入；与 2024 年预发布数据比较。工作文档 2.3 节 |

**Phase 0 已完成**（2026-12-23），结果见工作文档第 2 章。

## Phase 1：独立复现 Gaia BH3（计划，2026-12-23）

验收标准（proposal）：周期和质量与官方解在误差内一致，有完整误差分析。

**输入只用“题目”**：`results/03_bh3_astrometry.csv`（52 次过境，官方解用的数据）和 `results/03_bh3_rv.csv`（17 次 Gaia 视向速度）。拟合脚本不读 `data/bh3/answer/`，也不用 Mazeh et al. 表 1 的轨道参数作初值。比较放在最后一步，单独的脚本。

**说明**：做这一步的 AI 会话已经读过 Mazeh et al. (2026)，知道 BH3 的周期约 4400 天，所以这不是盲测，只是“拟合不以答案为输入”。真正的盲测留给作者决定。

| 步 | 内容 | 工具 |
| --- | --- | --- |
| 1 | 周期搜索：对 (P, e, M0) 网格，天体测量和视向速度各自做线性最小二乘（Thiele–Innes 系数；γ 和两个速度系数），χ² 相加，找最小值。P 取 100–20000 天对数网格 | numpy |
| 2 | 联合拟合：以第 1 步的最佳点为初值，用 kepmodel `AstroRvModel` 拟合（物理参数 P、a₁、e、ω、i、Ω、M0，加位置、自行、视差、γ；天体测量和视向速度各加一个抖动项） | kepmodel |
| 3 | 误差：emcee 采样后验，单核，有时间上限 | emcee |
| 4 | 推导量：视差改正 `tentative_parallax_bias`（来自 `gaia_source`，是校准量不是答案）；a₀、质量函数；M₂ 需要可见星质量 M₁，取文献值并给出 M₂ 随 M₁ 的变化 | numpy |
| 5 | 交叉检验：Octofitter 用同样输入独立拟合（限 2 线程，有时间上限） | Octofitter |
| 6 | 比较：与官方 NSS 解（`answer/nss_two_body_orbit.csv`，只用 Gaia 数据）逐项比较，以 σ 计；再与 Mazeh et al. 表 1 的改进解（加了地面视向速度）比较作参考 | — |

不在 Mac 上跑长时间满负荷计算：单个计算限 2 个核、低优先级，超过 30 分钟停下。

**进度（2026-12-23 01:10）**：第 1–6 步都做完，见工作文档第 3 章。
- 周期搜索给出 P ≈ 4435 天；kepmodel 联合拟合 + emcee：P = 4090 ± 88 天，e = 0.7233 ± 0.0045，M₂ = 34.0 ± 0.6 M☉（M₁ = 0.81 ± 0.05）。Octofitter 独立拟合结果相同。
- 与官方 DR4 NSS 解（同一份数据）比：13 个参数全在 0.75σ 以内。
- 与 Mazeh et al. (2026) 表 1 比：P、e、M₂ 差约 3.4σ（表 1 是 4400 天、31.1 M☉）。官方 NSS 解自己推出的 M₂ 也是 34.6，所以差别来自表 1 另加的地面视向速度。
- **待作者决定**：Phase 1 是否算完成（proposal 暂不打勾）、要不要去找地面视向速度、要不要做真正的盲测。见工作文档 3.7 节。

**补充（2026-12-23 凌晨，作者要求 AI 自己判断）**：
- 加了 5 次公开的地面视向速度。Vanden Broeck et al. (2026) 的那一点判断为没做质心改正，改正后与轨道相符。
- 加地面数据后 P = 4274 ± 58 天，a₀ 与表 1 一致，M₂ 仍是 34.1。
- 表 1 自己列出的 a₀、ϖ、P 推出的 M₂ 是 32.0，与表中的 31.1 也不一致。
- 稳健性检查都在 1σ 内。
- **判断 Phase 1 通过**，proposal 已打勾；与表 1 的质量差别记为已知不一致。见工作文档 3.8–3.11 节。

## Phase 2：复现 BH1、BH2 和几个 DR4 新黑洞（计划，2026-12-23 凌晨，AI 自定）

验收标准（proposal）：周期和质量与官方解在误差内一致，并记录与官方不一致的地方。

**选源**（名字只用来查 source_id；选法是覆盖不同的解类型和周期，不看结果）：

| 源 | 官方解类型 | 周期量级 | 为什么选 |
| --- | --- | --- | --- |
| BH1 | AstroSpectroSB1（档案里是加了地面视向速度的改进解） | 186 天 | proposal 点名 |
| BH2 | 同上 | 1277 天 | proposal 点名 |
| BH12 | AstroSpectroSB1 | 1800 天 | 新黑洞，天体测量 + RVS |
| BH26 | AstroSpectroSB1 | 2000 天 | 同上，光心轨道大 |
| BH22 | Orbital（只有天体测量） | 104 天 | 新黑洞，短周期、高偏心率 |
| BH6 | Orbital | 2950 天 | 新黑洞，长周期（超过观测跨度的一半） |

**做法**：和 BH3 完全相同（`src/lib/p2.py`）：
1. 按官方解的标记合并过境；视向速度只在官方解用了时才用。
2. 周期搜索：P 取 10–20000 天，500 点。
3. kepmodel 拟合：先固定抖动为 0，再放开抖动；没有视向速度时用 Thiele–Innes 参数起步，再换成物理参数。
4. emcee 采样后验。
5. 推导量：M1 取官方候选表的 m1（恒星模型的结果）。
6. 最后用单独的脚本和 `answer/` 里的 DR4 NSS 解、Mazeh 表 1 比较。

BH1、BH2 档案里的候选表给的是加了地面视向速度的解；DR4 `nss_two_body_orbit` 里如果有只用 Gaia 数据的解，就主要和它比。

**算力**：作者同时在跑别的任务，所以同一时间只跑一个单核进程，`nice -n 19`。

**进度（2026-12-23 02:40）**：Phase 2 做完，见工作文档第 4 章。
- 六个源的轨道都和官方 DR4 NSS 解一致。BH1、BH2、BH22、BH6 只用天体测量，都在 0.5σ 以内；BH12、BH26 在零点改正后基本在 1σ 以内。
- **发现**：联合拟合时视差零点要放进模型，否则质量函数偏大约 9%。放进去以后，三个带视向速度的源的天体测量质量函数都和官方一致。BH3 加地面数据后 M₂ = 32.3 ± 0.5，与表 1 差 1.5σ，Phase 1 和表 1 的质量差别也因此找到了原因。
- **记录的不一致**：
  - 官方 AstroSpectroSB1 解列出的 K₁ 和它自己的几何参数不自洽；
  - BH6 的后验没收敛，周期比观测跨度长；
  - BH1 的标记表里另有一个 OpticalPair 解，没有分析。
- **判断 Phase 2 通过**，proposal 已打勾。
