# 数据清单

每下载一份数据登记一行。“进 git”为否的文件，按“怎么下载”一栏重新取得。

Gaia 档案 TAP 地址：`https://gea.esac.esa.int/tap-server/tap/sync`（同步查询，CSV 输出）。这台 Mac 上 Python 自带的 ssl 不认 ESA 的证书链，所以脚本用 `curl` 下载，不关证书检查。

| 文件 | 内容 | 来源 | 怎么下载 | 日期 | 大小 | 行数 | 进 git |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `data/bh_two_body_orbit.csv` | 黑洞候选表全表（126 个源，76 个字段） | `gaiadr4.bh_two_body_orbit` | `src/01_bh_table.py`：`SELECT * FROM gaiadr4.bh_two_body_orbit` | 2026-12-22 | 203 KB | 126 | 是 |
| `data/bh_two_body_orbit_columns.csv` | 上表的字段说明和单位 | `tap_schema.columns` | `src/01_bh_table.py` | 2026-12-22 | 5 KB | 75 | 是 |
| `data/gaiadr4_tables.csv` | DR4 档案所有表的名字和说明 | `tap_schema.tables` | `SELECT table_name, description FROM tap_schema.tables WHERE table_name LIKE 'gaiadr4.%'` | 2026-12-22 | 29 KB | 143 | 是 |
| `refs/2612.04279v1.pdf`（repo 根目录） | 论文 | arXiv 2612.04279 v1 | arxiv.org 下载 | 2026-12-21 | 6.5 MB | — | 否 |
| `data/bh3/EPOCH_ASTROMETRY.xml` | BH3 逐次天体测量：每行一次过境，逐 CCD 的数组（DATAMODEL_GAIA） | DataLink `EPOCH_ASTROMETRY`，DR4 4318465066420528000 | `src/03_bh3_download.py`（astroquery 匿名） | 2026-12-23 | 98 KB | 77 | 是 |
| `data/bh3/EPOCH_FLAGS_NSS.xml` | 官方 NSS 解用了哪些过境、CCD、视向速度 | DataLink `EPOCH_FLAGS_NSS` | 同上 | 2026-12-23 | 9 KB | 55 | 是 |
| `data/bh3/EPOCH_PARAMETERS_RVS_SINGLE.xml` | BH3 的 Gaia RVS 逐次视向速度 | DataLink `EPOCH_PARAMETERS_RVS_SINGLE` | 同上 | 2026-12-23 | 11 KB | 17 | 是 |
| `data/bh3/gaia_source.csv` | BH3 在 `gaia_source` 中的一行 | `gaiadr4.gaia_source` | 同上（TAP，curl） | 2026-12-23 | 3 KB | 1 | 是 |
| `data/bh3/answer/nss_two_body_orbit.csv` | 官方 NSS 轨道解（只用 Gaia 数据）。**答案，Phase 1 拟合不读** | `gaiadr4.nss_two_body_orbit` | 同上 | 2026-12-23 | 4 KB | 1 | 是 |
| `data/bh3/prerelease_2024/vizier_J_A+A_686_L2.xml` | Gaia Collaboration, Panuzzo et al. (2024) 的 BH3 预发布逐次数据：表 B.1 逐 CCD 天体测量（622 行），表 B.2 视向速度（17 行）。对照用 | VizieR J/A+A/686/L2（CDS 主站不可用，用哈佛镜像 vizier.cfa.harvard.edu） | 同上 | 2026-12-23 | 109 KB | 622 + 17 | 是 |

由上面数据生成、Phase 1 直接使用的输入表（`src/03_bh3_inputs.py`）：`results/03_bh3_astrometry.csv`（52 次过境）、`results/03_bh3_astrometry_current_filters.csv`（43 次，对照）、`results/03_bh3_rv.csv`（17 次）。

Phase 1 的采样结果（`data/large/`，不进 git，重跑脚本可得）：`05_bh3_chain.npz`（emcee 10 万个样本和推导量，25 MB，`src/05_bh3_fit.py`）、`06_bh3_octofitter_chain.csv` 和 `06_bh3_octofitter_chain_full.csv`（Octofitter 2000 个样本，`src/06_bh3_octofitter.jl`）。

BH3 的地面视向速度（2026-12-23 补，进 git）：`data/bh3/ground_rv/bh3_ground_rv.csv`（5 点：Gaia Collaboration, Panuzzo et al. (2024) 表 C.1 的 4 点，Vanden Broeck et al. (2026) 的 1 点，照原文抄）；`bh3_ground_rv_v2.csv`（Vanden Broeck 那一点做了质心改正，理由见工作文档“加地面视向速度”一节；拟合用这个文件）。

## Phase 2（2026-12-23，进 git）

| 文件 | 内容 | 来源 | 怎么下载 | 大小 |
| --- | --- | --- | --- | --- |
| `data/p2/<名>/EPOCH_ASTROMETRY.xml`、`EPOCH_FLAGS_NSS.xml`、`EPOCH_PARAMETERS_RVS_SINGLE.xml` | BH1、BH2、BH12、BH26、BH22、BH6 的逐次数据（有视向速度的才有 RVS 文件） | DataLink | `src/10_p2_download.py` | 共约 1 MB |
| `data/p2/<名>/answer/nss_two_body_orbit.csv`、`gaia_source.csv` | 官方 NSS 解（答案，拟合不读）和源参数 | TAP，选列（`SELECT *` 今晚常失败） | 同上 | — |
| `data/p2/BH3` | 指向 `../bh3` 的链接 | — | — | — |

Phase 2 的采样结果在 `data/large/p2_*_chain.csv.gz`（不进 git，`src/11_p2_fit.py` 重跑可得）。

## Phase 3（2026-12-23）

| 文件 | 内容 | 来源 | 怎么下载 | 大小 |
| --- | --- | --- | --- | --- |
| `data/p3/<source_id>/EPOCH_ASTROMETRY.xml`、`EPOCH_FLAGS_NSS.xml`（不进 git） | 41 个自助法否定源和 18 个可靠 Orbital 源的逐次天体测量和 NSS 标记；另有 3 个“无天体测量信号”和 1 个“伴星发光”源的逐次天体测量 | DataLink | `src/13_p3_download.py`、`src/21_p3_dl_other.py` | 共约 8 MB |
| `data/p3/<source_id>/EPOCH_PARAMETERS_RVS_SINGLE.xml`（不进 git） | 16 个“和视向速度不符”源和 18 个可靠 Orbital 源的 RVS 逐次视向速度（DataLink 不稳，部分没下到） | DataLink | `src/18_p3_rv_download.py`（重跑补下） | — |
| `data/p3/<source_id>/EPOCH_PHOTOMETRY.xml`（不进 git） | 5 个食双星的逐次测光 | DataLink | `src/21_p3_dl_other.py` | — |
| `data/p3/answer/spurious_signal.csv` | 126 个候选的扫描角假信号统计量 | `gaiadr4.spurious_signal` | TAP，选列，`WHERE source_id IN (...)` | 13 KB |
| `data/p3/answer/all_source_rvs.csv` | 126 个候选的 RVS 汇总量（振幅、散布、误差） | `gaiadr4.all_source_rvs` | 同上 | — |
| `data/p3/answer/vari_classifier_result.csv`、`vari_eclipsing_binary.csv` | 变星分类和食双星表（126 个里只有 80 个、1 个有记录） | `gaiadr4.vari_*` | 同上 | — |
| `data/p3/answer/gaia_source_astro.csv` | 126 个候选的 RUWE、额外噪声、视差、星等 | `gaiadr4.gaia_source` | 同上 | — |

`data/p3/<source_id>/` 下的原始 XML 不进 git：VOTable 里 base64 编码的数组被 GitHub 推送保护误判为 Dropbox 令牌，推送被拒。`data/p3/answer/` 的 CSV 进 git。

DataLink 服务器 2026-12-23 上午反复断开连接（curl 直连也一样），TAP 正常；下载脚本都会跳过已有文件，重跑即可补下。

## Phase 3 补：批量下载库（2026-12-23）

| 文件 | 内容 | 来源 | 怎么下载 | 进 git |
| --- | --- | --- | --- | --- |
| `data/p3/<source_id>/bulk_ea.parquet`、`bulk_fl.parquet`、`bulk_rv.parquet` | 逐次天体测量（G<16 的 Golden Sample）、NSS 标记、RVS 逐次视向速度，只含该源的行 | `https://gaia-dr4.eu-1.cdn77-storage.com/Gaia/gdr4/`（`cdn.gea.esac.esa.int` 的存储后端） | `src/28_p3_bulk_fetch.py 产品 source_id ...` | 否（重跑可得） |
| `data/p3/bulk_index/*_sizes.txt` | 三个产品的文件清单（库里的 `_data_file_sizes.txt`），用来定位分区 | 同上 | curl | 是 |

和 DataLink 同一源的文件逐行比较过，内容相同（1625869323125093888 的天体测量 107 行、标记 81 行）。比 DataLink 快得多（每个源 1–10 秒），DataLink 不稳时优先用。逐次天体测量只有 G<16 的源。
