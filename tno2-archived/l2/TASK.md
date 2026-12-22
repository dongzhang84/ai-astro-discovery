# 任务：在旧的巡天数据里找回天体 A

之前的一次会话（任务见 `TASK1.md`）在三个 TESS 扇区里盲搜，找到一个缓慢移动的天体 A，并只用 TESS 数据算出了轨道。结果在 `results/`（先看 `report.md`、`objects.csv`），代码在 `src/`，中间文件在 `work/`。轨道后验样本在 `work/chain_v2.npy`，参数含义见 `src/joint.py` 和 `src/orbit.py`。

请用这条轨道预测 A 在 2009–2015 年的位置，到 Pan-STARRS1（PS1）的公开数据里找它，然后改进轨道。A 可能在里面，也可能太暗、没被拍到或没被收录。找不到就如实说找不到。

## 规则

- 网络只放行两个网站：`catalogs.mast.stsci.edu` 和 `ps1images.stsci.edu`。不能查别的资料，也不要去查 A 是不是已知天体。
- 不要靠记忆去找。如果认出了 A，写明是怎么认出来的。
- 怎样算找到，标准要在看候选之前定好，写进 `results2/log.md`。中途改动要写明。
- 要有对照：估计在同样大小的搜索范围里，碰巧出现假匹配的机会有多大。
- 没有人会回答你的问题，遇到选择自己决定并记下理由。

## 数据服务

- 单次曝光的探测（PS1 DR2 detection 表），CSV：
  `https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv?ra=..&dec=..&radius=..&pagesize=50000`
  ra、dec、radius 都是度。半径 0.05 度约 1 万行、10 MB、6 秒。`obsTime` 是 MJD，`filterID` 1–5 对应 g r i z y，`psfFlux` 单位是 Jy。同一前缀的 `mean.csv`、`stack.csv` 是平均和叠加星表。
- 某位置有哪些图像：`https://ps1images.stsci.edu/cgi-bin/ps1filenames.py?ra=..&dec=..&type=warp`（单次曝光图像）。切图：`https://ps1images.stsci.edu/cgi-bin/fitscut.cgi?red=文件名&ra=..&dec=..&size=240&format=fits`（每像素 0.25 角秒）。
- 请求不要太密，同时最多 4 个。数据总量不要超过 5 GB。

## 环境

`.venv/bin/python`（numpy、scipy、numba、astropy、requests、matplotlib）。沙箱里通过代理上网，requests 和 curl 会自动使用。Mac，16 核；请限制 BLAS 线程数。astropy 自带的地球位置可以用，精度足够；Haleakala 天文台代码是 F51。
在所有工作做完之前不要结束回答，一旦结束会话就关闭了。

## 要交的东西（都放 `results2/`）

1. `detections.csv`：你认为属于 A 的每次探测：MJD、RA、Dec、误差、波段、星等、与预测位置的偏差、判断理由。
2. `orbit.csv`：加入这些位置后的轨道和误差，与原来只用 TESS 的轨道并排。
3. `report.md`：中文，简短。做法、结果、碰巧匹配的概率、有多大把握、哪里可能错。
4. `log.md`：过程记录，包括不行的做法和出过的错。
代码放 `src2/`，下载和中间文件放 `work2/`。

时间上限约 2 小时。
