# Phase 1 第 5 步：用 Octofitter 独立拟合 BH3（交叉检验 kepmodel 的结果）。
# 用法（在 gaia/ 下）：JULIA_NUM_THREADS=1 nice -n 19 julia --project=julia src/06_bh3_octofitter.jl [迭代数]
# 输入：results/03_bh3_astrometry.csv（52 次过境）、results/03_bh3_rv.csv（17 次视向速度）。不读 data/bh3/answer/。
# 模型：A（可见星，flux=1，质量先验 N(0.81, 0.05)，取自 Gaia Collaboration, Mazeh et al. 2026 表 1）+ b（暗伴星，flux=0）。
#   天体测量：GaiaDR4AstromObs，光心 = A，相对质心；参考系锚定到 A（Octofitter 教程 "Anchoring the frame to the star"）。
#   视向速度：RadialVelocityObs，A 相对质心；透视加速度对 BH3 约 0.3 m/s/yr，远小于误差，按已改正处理。
# 不给初值，由 Octofitter 自己的初始化（Pathfinder）找起点。
using Octofitter, Distributions, CSV, DataFrames, Random, Statistics, Printf

const T_REF_MJD = 57936.375        # J2017.5 = JD 2457936.875 = MJD 57936.375（Gaia DR4 参考历元）
const NITER = length(ARGS) > 0 ? parse(Int, ARGS[1]) : 2000
ast = CSV.read("results/03_bh3_astrometry.csv", DataFrame)
rvd = CSV.read("results/03_bh3_rv.csv", DataFrame)
# 视差零点放进拟合（同 kepmodel，见 src/lib/bh3_model.py）：沿扫描位置扣掉 bias × 视差因子，拟合视差即改正视差
const ZP_BIAS = CSV.read("data/bh3/gaia_source.csv", DataFrame).tentative_parallax_bias[1]
astro_tab = DataFrame(epoch = ast.time_jd .- 2400000.5, scan_pos_angle = rad2deg.(ast.scan_angle_rad),
                      parallax_factor_al = ast.parallax_factor_al, centroid_pos_al = ast.pos_al_mas .- ZP_BIAS .* ast.parallax_factor_al,
                      centroid_pos_error_al = ast.pos_al_err_mas)
rv_tab = DataFrame(epoch = rvd.time_jd .- 2400000.5, rv = rvd.rv_kms .* 1e3, σ_rv = rvd.rv_err_kms .* 1e3)

A = Body(name = "A", variables = @variables begin
    mass ~ truncated(Normal(0.81, 0.05), lower = 0.1)   # M☉
    flux = 1.0
end)
b = Body(name = "b", about = A, variables = @variables begin
    mass ~ LogUniform(0.1, 300)        # M☉
    flux = 0.0
    a ~ LogUniform(0.1, 300)           # AU，相对轨道半长轴
    e ~ Uniform(0, 0.99)
    ω ~ UniformCircular()
    i ~ Sine()
    Ω ~ UniformCircular()
    θ ~ UniformCircular()
    epoch = $T_REF_MJD
end)

gaia_obs = GaiaDR4AstromObs(astro_tab, target = Photocentre, ref = Barycentre, name = "GaiaDR4",
    variables = @variables begin
        astrometric_jitter ~ LogUniform(0.00001, 10)     # mas
        ra_offset_mas  = system.bary_ra_offset_mas
        dec_offset_mas = system.bary_dec_offset_mas
        pmra  = system.bary_pmra
        pmdec = system.bary_pmdec
        ref_epoch = $T_REF_MJD
    end)
rv_obs = RadialVelocityObs(rv_tab, target = A, ref = Barycentre, name = "GaiaRVS", secular_acceleration = :data_corrected,
    variables = @variables begin
        jitter ~ LogUniform(0.1, 20000)                  # m/s
        offset ~ Uniform(-1e6, 1e6)                      # m/s，系统速度
    end)

sys = System(name = "BH3", bodies = [A, b], observations = [gaia_obs, rv_obs],
    variables = @variables begin
        plx_A   ~ Uniform(0, 100)
        pmra_A  ~ Uniform(-1000, 1000)
        pmdec_A ~ Uniform(-1000, 1000)
        ra_offset_A_mas  ~ Normal(0, 1000)
        dec_offset_A_mas ~ Normal(0, 1000)
        plx_interim = plx_A
        Δ = anchor_offsets(system_interim, :A, $T_REF_MJD)
        plx = barycentre_parallax(plx_A, Δ.dz)
        bary_pmra  = pmra_A  - Δ.pmra
        bary_pmdec = pmdec_A - Δ.pmdec
        bary_ra_offset_mas  = ra_offset_A_mas  - Δ.ra_cosdec
        bary_dec_offset_mas = dec_offset_A_mas - Δ.dec
    end)

model = Octofitter.LogDensityModel(sys; verbosity = 2)
t0 = time()
rng = Xoshiro(20261223)
init_chain = initialize!(model)
println(@sprintf("初始化完成，%.0f 秒", time() - t0))
chain = octofit(rng, model; adaptation = 1000, iterations = NITER)
println(@sprintf("采样完成，总用时 %.0f 秒", time() - t0))

full = DataFrame(chain); CSV.write("data/large/06_bh3_octofitter_chain_full.csv", full)   # 先存整条链
println("链的列：", join(names(full), ", "))
Mtot = vec(chain["A_mass"]) .+ vec(chain["b_mass"])
P_d = 365.25 .* sqrt.(vec(chain["b_a"]) .^ 3 ./ Mtot)            # 开普勒第三定律（AU、年、M☉）
col(n) = vec(chain[n])
cols = Dict("P_d" => P_d, "b_mass" => col("b_mass"), "A_mass" => col("A_mass"), "b_a" => col("b_a"),
            "b_e" => col("b_e"), "b_i_deg" => rad2deg.(col("b_i")), "plx" => col("plx"),
            "plx_A" => col("plx_A"), "astrometric_jitter" => col("GaiaDR4_astrometric_jitter"),
            "rv_jitter_ms" => col("GaiaRVS_jitter"), "rv_offset_ms" => col("GaiaRVS_offset"))
out = DataFrame(cols); CSV.write("data/large/06_bh3_octofitter_chain.csv", out)
open("results/06_bh3_octofitter.txt", "w") do io
    println(io, @sprintf("Octofitter %s，NUTS：适应 1000 步，采样 %d 步，单链；总用时 %.0f 秒", pkgversion(Octofitter), NITER, time() - t0))
    for k in sort(collect(keys(cols)))
        q = quantile(cols[k], [0.16, 0.5, 0.84])
        println(io, @sprintf("%-20s %12.6g  -%-10.4g +%-10.4g", k, q[2], q[2] - q[1], q[3] - q[2]))
    end
end
print(read("results/06_bh3_octofitter.txt", String))
