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

待补：BH3 的地面视向速度（Gaia Collaboration, Mazeh et al. (2026) 改进解用到的：Gaia Collaboration, Panuzzo et al. (2024) 和 Vanden Broeck et al. (2026)）。
