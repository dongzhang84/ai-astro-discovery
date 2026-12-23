# Phase 0 第 2 步：检查 Octofitter 能否读入 DR4 逐次天体测量。
# 用法（在 gaia/ 下）：julia --project=julia src/02_octofitter_check.jl <临时目录>/bh3_binned_for_octofitter.csv
# 输入由 src/02_tools_check.py 生成：nsstools-dr4 按官方解标记合并的 52 次过境。
# Octofitter 9 要求列 epoch（MJD）、scan_pos_angle（度）、parallax_factor_al、centroid_pos_al、centroid_pos_error_al。
using Octofitter, CSV, DataFrames, Statistics
t = time()
df = CSV.read(ARGS[1], DataFrame)
obs = GaiaDR4AstromObs(df, name="GaiaDR4")
ep = obs.table.epoch
println("GaiaDR4AstromObs 建成：", length(ep), " 次过境，MJD ", round(minimum(ep), digits=1), "–", round(maximum(ep), digits=1),
        "，误差中位数 ", round(median(obs.table.centroid_pos_error_al), digits=3), " mas，用时 ", round(time() - t, digits=1), " 秒")
