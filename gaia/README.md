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
