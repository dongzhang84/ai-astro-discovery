# 数据清单

每下载一份数据登记一行。“进 git”为否的文件，按“怎么下载”一栏重新取得。

Gaia 档案 TAP 地址：`https://gea.esac.esa.int/tap-server/tap/sync`（同步查询，CSV 输出）。这台 Mac 上 Python 自带的 ssl 不认 ESA 的证书链，所以脚本用 `curl` 下载，不关证书检查。

| 文件 | 内容 | 来源 | 怎么下载 | 日期 | 大小 | 行数 | 进 git |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `data/bh_two_body_orbit.csv` | 黑洞候选表全表（126 个源，76 个字段） | `gaiadr4.bh_two_body_orbit` | `src/01_bh_table.py`：`SELECT * FROM gaiadr4.bh_two_body_orbit` | 2026-12-22 | 203 KB | 126 | 是 |
| `data/bh_two_body_orbit_columns.csv` | 上表的字段说明和单位 | `tap_schema.columns` | `src/01_bh_table.py` | 2026-12-22 | 5 KB | 75 | 是 |
| `data/gaiadr4_tables.csv` | DR4 档案所有表的名字和说明 | `tap_schema.tables` | `SELECT table_name, description FROM tap_schema.tables WHERE table_name LIKE 'gaiadr4.%'`（命令见工作文档 2.1 节和 CHANGELOG） | 2026-12-22 | 29 KB | 143 | 是 |
| `refs/2612.04279v1.pdf`（repo 根目录） | 论文 | arXiv 2612.04279 v1 | arxiv.org 下载 | 2026-12-21 | 6.5 MB | — | 否 |
