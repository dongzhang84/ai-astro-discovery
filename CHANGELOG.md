# 变更记录

每做完一步记几行：做了什么、得到什么、还欠什么。细节在 `tno2/notes/` 和 `gaia/notes/`。最新的在最上面。

## 2026-12-23

- **Gaia Phase 1 补完，判断通过**（作者要求 AI 自己判断）。稳健性检查（43 次过境、不加抖动、误差放大、M₁ 取 0.6–1.0）结果都在 1σ 内。加 5 次公开的地面视向速度（Gaia Collaboration, Panuzzo et al. 2024 的 4 次，Vanden Broeck et al. 2026 的 1 次）：Vanden Broeck 那一点偏离 21 km/s，判断为没做质心改正，改正后相符；结果 P = 4274 ± 58 天，a₀ = 28.28 ± 0.32 mas（表 1：28.15），M₂ = 34.1 ± 0.6（表 1：31.1）。表 1 自己的 a₀、ϖ、P 推出 M₂ = 32.0，与表中值也不一致。另发现文档把 J2017.5 写成 JD 2457936.0（应为 .875），不影响拟合，另写改正一节。proposal 的 Phase 1 已打勾。
- **Gaia Phase 1：独立复现 BH3**（作者睡觉时 AI 自己做；不是盲测，AI 读过答案）。只用 DR4 的 52 次过境天体测量和 17 次 RVS 视向速度。周期搜索得 P ≈ 4435 天；kepmodel 联合拟合 + emcee：P = 4090 ± 88 天，e = 0.7233 ± 0.0045，M₂ = 34.0 ± 0.6 M☉（M₁ = 0.81 ± 0.05）；Octofitter 独立拟合一致。与官方 DR4 NSS 解比，13 个参数都在 0.75σ 以内；与 Gaia Collaboration, Mazeh et al. (2026) 表 1 比，P、e、M₂ 差约 3.4σ（表 1：4400 天、31.1 M☉），原因是表 1 另加了地面视向速度（NSS 解自己推出的 M₂ 也是 34.6）。待作者决定：Phase 1 算不算完成、要不要找地面视向速度、要不要做盲测。见工作文档第 3 章（16 页）。
- **Gaia Phase 0 第 3 步：BH3 逐次数据，Phase 0 完成**。`gaia/data/bh3/` 存了三种 DataLink 产品（77 次过境天体测量、官方标记、17 次 RVS 视向速度）、`gaia_source` 一行，官方 NSS 解放在 `answer/`（拟合不读）。整理出 Phase 1 输入：官方标记合并的 52 次过境、17 次视向速度。与 Gaia Collaboration, Panuzzo et al. (2024) 的预发布数据比：扣掉约 0.9 mas 的参考点偏移后位置一致，视向速度完全相同；时间约定差一个质心修正量（最多 345 秒），原因未查。地面视向速度 VizieR 上没有，待补。见工作文档 2.3 节。
- **Gaia Phase 0 第 2 步补：装 Octofitter**。juliaup 装 Julia 1.13.5，`gaia/julia/` 独立环境装 Octofitter 9.1.0；预编译限 4 个并行任务，1.7 分钟。BH3 的 52 次过境写成 Octofitter 格式后能读入（`gaia/src/02_octofitter_check.jl`），注意扫描角要从弧度转为度。Phase 1 用 kepmodel 做主拟合，Octofitter 做交叉检验。

## 2026-12-22

- **Gaia Phase 0 第 2 步：工具**。环境 `gaia/.venv`，版本记在 `gaia/requirements.txt`。astroquery 能匿名从 DataLink 下载 BH3 的逐次天体测量（77 次过境，每次约 10 个 CCD 的数组）和 `EPOCH_FLAGS_NSS`，档案很慢，每次 25–50 秒。官方 nsstools-dr4 按官方解的标记合并成 52 次过境（误差中位数 0.03 mas）；kepmodel 的 `AstroModel` 能直接读入并拟合。Octofitter 次日补装（见 12-23）；orvara 不支持 DR4 逐次数据，不选。脚本 `gaia/src/02_tools_check.py`，见工作文档 2.2 节。
- **工作文档改用正规引用**：`gaia_calc.tex` 里的“论文”全部改为作者-年份引用（natbib），主要文献写作 Gaia Collaboration, Mazeh et al. (2026)。新增 `gaia/latex/refs.bib`，8 条，信息来自其参考文献表和 arXiv 摘要页。补引了 BH1、BH2、BH3 的发现文章，Wang et al. (2024)，Müller-Horn et al. (2025)，以及 DR4 后的外部工作 Zhao et al. (2026)、Srivastava (2026)。6 页，无 Overfull。
- **Gaia 文档改用 LaTeX 工作文档**：照 classical_particles 的 `calc_numerical.tex`，新开 `gaia/latex/gaia_calc.tex`（中文，xelatex，5 页），一个阶段一章。第 1 章出发点（论文做了什么、没做什么、我们的思路、各阶段与论文的关系），第 2 章 Phase 0（第 1 步结果搬入），附录为程序表。逐步的 Markdown 记录停用，`gaia/notes/01-候选表核对.md` 删除；README 只留入口和进度；DATA.md、用时表、本文件保留。
- **Gaia Phase 0 第 1 步：核对 126 条记录和表名**。新建 `gaia/`（README、数据清单 DATA.md、notes、src、results、data）。档案表 `gaiadr4.bh_two_body_orbit` 正好 126 行；26 个可靠候选和论文表 1 一一对上，周期、偏心率一致。分类计数 可靠 26 / 不确定 29 / 否定 71。一处不一致：论文说两个偏心率 > 0.98 的联合轨道被否定，档案里只有一个是否定，另一个是不确定。见工作文档 [`gaia/latex/gaia_calc.pdf`](gaia/latex/gaia_calc.pdf) 2.1 节。

## 2026-12-21

- **文件夹改名**：第一遍公开版本 `tno2/` 存档为 `tno2/archived/`（内容不变）；`tno2-extended/` 改名为 `tno2/`，以后以它为准。Python 环境移到新的 `tno2/.venv`。
- **L3 整块探测器盲搜**（第 19 扇区 1-4，不给方法）：3 小时 15 分、7.92 美元，比 V≈21.5 亮的 4 个已知天体全部找到（其中 1 个标为“可能”），没有报假天体。见 [记录](tno2/notes/10-l3-whole-ccd.md)。

- **tno2-extended 第 9 步，按 Codex 审查修正**（事后、知道答案，`tno2/` 不动）：25 个探测编号全部找回；改用数值积分重跑搜索和 104 条对照，结果不变；半长轴误差由 ±0.009 改为 ±0.04 au（主要来自 TESS 先验），与论文一致。见 [记录](tno2/notes/09-codex-fixes.md)。

- 新增英文 `tno2/README.md` 和动图 `tno2/figs/ps1_orbit.gif`（Pan-STARRS 2010–2014 照片与 AI 定的轨道同步）；作图脚本 `tno2/src/tweet_figs.py`。

- **第 8 步 L2 旧数据找回**：没见过答案的会话只用盲搜的轨道，31 分钟在 Pan-STARRS1 里找到 14 晚 25 次探测，a = 62.637 ± 0.009（论文 62.645 ± 0.020）。还欠：比论文多出的晚上原因不明，ZTF 没做。见 [记录](tno2/notes/08-L2-旧数据找回.md)。写了 README。
- **第 7 步 L1 盲搜（条件丙，不给方法）**：Opus 5.5 自己想出办法，77 分钟、2.84 美元找到 TNO-2，位置误差约 0.1 像素，轨道与论文一致。限制：天区是给定的，只跑了一次，移动叠加是训练时可能见过的旧方法。见 [记录](tno2/notes/07-L1-盲搜-不给方法.md)。
- **第 6 步 L1 盲搜（条件甲）**：全新、断网的 Opus 5.5 会话，26 分钟、2.07 美元，独立找到 TNO-2，三个扇区位置误差都小于 0.2 像素，自己连出的轨道与论文一致。限制：天区和方法是给定的，只跑了一次。代码和结果在 `tno2/l1/a/`。见 [记录](tno2/notes/06-L1-盲搜.md)。
- **第 5 步 L0 第 73 扇区，L0 完成**：做法不变，在预测位置探测到 TNO-2，S/N 8.0（论文 9.5），流量 1.10 ± 0.14（论文 1.02 ± 0.11）。写了 [用时](tno2/notes/用时.md) 和 L1 材料清单草案。见 [记录](tno2/notes/05-L0-第73扇区.md)。
- **第 4 步 L0 第 59 扇区**：在预测位置探测到 TNO-2，S/N 9.7（论文 10.6）。第一次的错时对照有 +7.7σ，查出漏了两步处理、遮罩不对称，改好后两个扇区重跑，第 19 扇区 S/N 变为 12.1。还欠：两个扇区流量都比论文高约 30%，未查明；第 73 扇区。见 [记录](tno2/notes/04-L0-第59扇区.md)。
- 开始自动记录程序用时（`tno2/notes/runtime.csv`）。

## 2026-12-20

- **第 3 步 L0 第 19 扇区**：流程跑通，在预测位置探测到 TNO-2，S/N 11.1（论文 10.3），流量 0.94 ± 0.08 e⁻/s（论文 0.81 ± 0.08）。还欠：流量偏高和约 −0.1 的零点偏差没查清；第 59、73 扇区。见 [记录](tno2/notes/03-L0-第19扇区.md)。
- **建立文档记录**：`tno2/notes/` 每步一份工作记录，`ai-logs/` 记 AI 的表现，本文件记流水账。第 1、2 步已补记。
- **第 2 步 轨道和切图**（`bf63ba3`）：表 1 的轨道不完整，从论文图 1 的矢量路径补全；三个扇区的相机-CCD 和距离与论文一致；第 19 扇区切图已下载（195×195 像素，1155 帧）。还欠：用数据检验位置。见 [记录](tno2/notes/02-轨道和切图.md)。
- **第 1 步 环境**（`4ebb491`）：Python 3.12，TGLC 0.8.1。见 [记录](tno2/notes/01-环境.md)。
