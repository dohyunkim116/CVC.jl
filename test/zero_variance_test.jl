using CVC, Test, Random, LinearAlgebra, Statistics, Logging

# Tests of the exclusion of SNPs whose genotypes have zero variance in the sample (monomorphic in the analysis
# sample, all heterozygous, or all missing). Such a SNP has an all-zero standardized column. Before the fix it
# still counted in M_k, so tr(K_k) = tr(X_k X_kᵀ) / M_k fell below the n that the identity column of the normal
# equations assumes, and the estimates were biased: under a null trait, h2k of that partition ≈ -β h2e.
# All data are synthetic and written to temporary directories.
zv_message(k, m0, M) = "CVC: partition $k: $m0 of $M SNPs have zero variance in the sample; excluded (M_k now $(M - m0))"

# PLINK .bed genotype codes (SnpArrays convention): 0x00 homozygous A1, 0x01 missing, 0x02 heterozygous,
# 0x03 homozygous A2. Genotype matrices below are n × M matrices of these codes.
const ZV_CODE = (0x00, 0x02, 0x03) # additive genotype 0, 1, 2
const ZV_KINDS = Dict(             # zero-variance SNPs, as functions of the person index
    :homA1 => i -> 0x00, :homA2 => i -> 0x03, :het => i -> 0x02, :missing => i -> 0x01,
    :homA1_missing => i -> isodd(i ÷ 7) ? 0x01 : 0x00, :homA2_missing => i -> i % 10 == 0 ? 0x01 : 0x03)
zv_column(kind, n) = UInt8[ZV_KINDS[kind](i) for i in 1:n]

# M SNPs with MAF drawn from (lo, hi); a share `miss` of the genotypes is missing
function zv_snps(rng, n, M, lo, hi; miss = 0.0)
    G = Matrix{UInt8}(undef, n, M)
    for j in 1:M
        p = lo + (hi - lo) * rand(rng)
        for i in 1:n
            G[i, j] = rand(rng) < miss ? 0x01 : ZV_CODE[(rand(rng) < p) + (rand(rng) < p) + 1]
        end
    end
    any(j -> length(unique(filter(!=(0x01), G[:, j]))) < 2, 1:M) && error("a drawn SNP is not polymorphic")
    G
end

# Insert zero-variance SNPs: (p, kind) places a new SNP before the p-th SNP of G (p = M + 1 appends); p ascending
function zv_insert(G, adds)
    cols = [G[:, j] for j in 1:size(G, 2)]
    for (i, (p, kind)) in enumerate(adds)
        insert!(cols, p + i - 1, zv_column(kind, size(G, 1)))
    end
    reduce(hcat, cols)
end

function zv_pack(codes::AbstractVector{UInt8})
    col = zeros(UInt8, (length(codes) + 3) >> 2)
    for (i, c) in enumerate(codes)
        col[(i + 3) >> 2] |= c << (((i - 1) & 0x03) << 1)
    end
    col
end

# G1.bed/.bim/.fam, ..., GK.bed/.bim/.fam in dir, one partition per genotype matrix
function zv_write_plink(dir, Gs)
    n = size(Gs[1], 1)
    for (k, G) in enumerate(Gs)
        open(joinpath(dir, "G$k.bed"), "w") do io
            write(io, UInt8[0x6c, 0x1b, 0x01])
            foreach(c -> write(io, zv_pack(c)), eachcol(G))
        end
        open(io -> foreach(j -> println(io, "$k\tsnp_$(k)_$(j)\t0\t$(j)\tA\tG"), 1:size(G, 2)), joinpath(dir, "G$k.bim"), "w")
        open(io -> foreach(i -> println(io, "$i\t$i\t0\t0\t0\t-9"), 1:n), joinpath(dir, "G$k.fam"), "w")
    end
    dir
end

# Standardized additive genotypes in Float64, as the package standardizes them: centred by the mean of the
# genotyped, scaled by the root mean square over all n people, missing = 0; zero-variance columns stay all zero.
function zv_dense(G)
    X = zeros(size(G))
    for j in axes(G, 2)
        obs = findall(!=(0x01), G[:, j])
        g = [c == 0x00 ? 0.0 : c == 0x02 ? 1.0 : 2.0 for c in G[obs, j]]
        g .-= mean(g)
        s = sqrt(sum(abs2, g) / size(G, 1))
        X[obs, j] .= s > 0 ? g ./ s : 0.0
    end
    X
end

# Exact (Float64, no random probes) normal equations of CVC for an uncensored or 0/1 trait, where the synthetic
# variables are the trait itself: T[k, l] = tr(P Kₖ P Kₗ), identity column n - tr(Hᵀ Kₖ H), corner n - rank(H),
# right-hand side yᵀ P Kₖ P y and yᵀ P y, with Kₖ = Xₖ Xₖᵀ / M[k]. M = the .bim counts reproduces the normal
# equations before the fix (zero-variance SNPs counted); M = the SNPs with nonzero variance, the fixed ones.
# Returns h2k (K genetic components, then the environmental one).
function zv_exact_h2k(X, M, H, y)
    K, n = length(X), size(H, 1)
    PX = [Xk .- H * (H' * Xk) for Xk in X]
    G = zeros(K + 1, K + 1)
    for k in 1:K, l in 1:K
        G[k, l] = sum(abs2, X[k]' * PX[l]) / (M[k] * M[l])
    end
    G[1:K, K + 1] .= [n - sum(abs2, H' * X[k]) / M[k] for k in 1:K]
    G[K + 1, 1:K] .= G[1:K, K + 1]
    G[K + 1, K + 1] = n - size(H, 2)
    Py = y .- H * (H' * y)
    φ = G \ [[sum(abs2, X[k]' * Py) / M[k] for k in 1:K]; dot(y, Py)]
    φ ./ sum(φ)
end

zv_z(x) = mean(x) / (std(x) / sqrt(length(x)))
zv_quiet(f) = with_logger(f, NullLogger())

# Data of the invariance tests: n = 2,000, K = 4 partitions of 300, 250, 200 and 150 SNPs (1% missing genotypes in
# the first two), a trait with h2 0.4 and about 30% censoring, covariates intercept + 2. The second copy adds 5
# zero-variance SNPs among the SNPs of partition 2 and appends 3 to partition 4.
function zv_invariance_data()
    rng = MersenneTwister(20261106)
    n = 2000
    Gs = [zv_snps(rng, n, 300, 0.01, 0.05; miss = 0.01), zv_snps(rng, n, 250, 0.05, 0.5; miss = 0.01),
          zv_snps(rng, n, 200, 0.05, 0.5), zv_snps(rng, n, 150, 0.05, 0.5)]
    X = reduce(hcat, zv_dense.(Gs))
    g = X * (randn(rng, size(X, 2)) .* (rand(rng, size(X, 2)) .< 0.2))
    y = sqrt(0.4) .* (g .- mean(g)) ./ std(g) .+ sqrt(0.6) .* randn(rng, n)
    c = 0.7 .+ randn(rng, n)
    w = [ones(n) randn(rng, n, 2)]
    adds = Dict(2 => [(1, :homA1), (100, :het), (101, :missing), (200, :homA2), (250, :homA1_missing)],
                4 => [(151, :homA2), (151, :homA1_missing), (151, :homA2_missing)])
    Gz = [haskey(adds, k) ? zv_insert(Gs[k], adds[k]) : Gs[k] for k in 1:4]
    (u = min.(y, c), δ = y .<= c, w = w,
     clean = zv_write_plink(mktempdir(), Gs), zero = zv_write_plink(mktempdir(), Gz))
end

# Data of the null tests: n = 2,000; partition 1 = 400 SNPs with MAF in (0.01, 0.05) and 200 monomorphic SNPs at
# random positions (f = 1/3); partitions 2 and 3 = 300 SNPs each with MAF in (0.05, 0.5); covariates intercept + 2.
function zv_null_data()
    rng = MersenneTwister(20261107)
    n = 2000
    G1 = zv_snps(rng, n, 600, 0.01, 0.05)
    for j in randperm(rng, 600)[1:200]
        G1[:, j] .= zv_column(isodd(j) ? :homA1 : :homA2, n)
    end
    Gs = [G1, zv_snps(rng, n, 300, 0.05, 0.5), zv_snps(rng, n, 300, 0.05, 0.5)]
    w = [ones(n) randn(rng, n, 2)]
    (dir = zv_write_plink(mktempdir(), Gs), X = zv_dense.(Gs), w = w, H = Matrix(svd(w).U),
     Mbim = [600, 300, 300], Mpoly = [400, 300, 300], rng = MersenneTwister(7))
end

const ZV_FIELDS = (:ϕ, :ϕse, :h2, :h2se, :h2k, :h2kse, :Jack, :ϕ_nn, :ϕse_nn, :h2_nn, :h2se_nn, :h2k_nn, :h2kse_nn, :Jack_nn)

@testset "zero-variance SNPs" begin
    d = zv_invariance_data()
    tmp = mktempdir()

    @testset "data without zero-variance SNPs: no message, nothing excluded" begin
        Random.seed!(1)
        m0 = @test_logs cvc(d.u, d.δ, d.w, d.clean, tmp; J = 20)
        @test m0.M0_k == zeros(Int, 4)
        @test m0.M_k == [300, 250, 200, 150]
        @test m0.snpcols == collect.([1:300, 1:250, 1:200, 1:150])
        fit_me!(m0)
        @test !occursin("zero variance", sprint(show, m0))
    end

    @testset "zero-variance SNPs are excluded: the same fit as without them" begin
        Random.seed!(1)
        m0 = cvc(d.u, d.δ, d.w, d.clean, tmp; J = 20)
        Random.seed!(1)
        m1 = @test_logs (:info, zv_message(2, 5, 255)) (:info, zv_message(4, 3, 153)) cvc(d.u, d.δ, d.w, d.zero, tmp; J = 20)
        @test m1.M0_k == [0, 5, 0, 3]
        @test m1.M_k == m0.M_k
        @test m1.Mtotal == m0.Mtotal == 900
        @test m1.M == m0.M && m1.M̃ == m0.M̃ && m1.J == m0.J
        @test m1.snpcols[2] == setdiff(1:255, [1, 101, 103, 203, 254])
        @test m1.snpcols[4] == collect(1:150)
        @test m1.randZ == m0.randZ
        fit_me!(m0)
        fit_me!(m1)
        for f in ZV_FIELDS                          # bit-identical: the excluded columns are never read
            @test getfield(m1, f) == getfield(m0, f)
        end
        hasfield(typeof(m1), :maf_mat_jack) && @test m1.maf_mat_jack == m0.maf_mat_jack
        @test 0.2 < m1.h2[] < 0.6
        @test occursin("Number of genotypes: 900", sprint(show, m1))
        @test occursin("Genotypes with zero variance in the sample: 8 (excluded)", sprint(show, m1))
    end

    @testset "SnpLinAlg path (sla = true) excludes them too" begin
        Random.seed!(1)
        m0 = cvc(d.u, d.δ, d.w, d.clean, tmp; J = 10)
        Random.seed!(1)
        m1 = zv_quiet(() -> cvc(d.u, d.δ, d.w, d.zero, tmp; J = 10))
        fit_me!(m0; sla = true)
        fit_me!(m1; sla = true)
        for f in ZV_FIELDS
            @test getfield(m1, f) == getfield(m0, f)
        end
    end

    @testset "exclusion that lowers J: the same fit as the filtered data" begin
        # partition 2 has 21 polymorphic SNPs plus 4 zero-variance ones: J = 24 is lowered to 21 only after the
        # exclusion, and the fit must equal the fit of the same data with the 4 SNPs removed (what plink --mac 1 gives)
        rng = MersenneTwister(11)
        n = length(d.u)
        G1, G2 = zv_snps(rng, n, 200, 0.05, 0.5), zv_snps(rng, n, 21, 0.05, 0.5)
        G2z = zv_insert(G2, [(1, :homA1), (8, :het), (15, :missing), (22, :homA2)])
        clean, zero = zv_write_plink(mktempdir(), [G1, G2]), zv_write_plink(mktempdir(), [G1, G2z])
        Random.seed!(1)
        m0 = zv_quiet(() -> cvc(d.u, d.δ, d.w, clean, tmp; J = 24))
        Random.seed!(1)
        m1 = @test_logs (:info, zv_message(2, 4, 25)) (:info, r"^Reducing jackknife blocks from 24 to 21") cvc(d.u, d.δ, d.w, zero, tmp; J = 24)
        @test m1.J == m0.J == 21 && m1.M == m0.M && m1.M̃ == m0.M̃
        @test m1.M_k == m0.M_k == [200, 21] && m1.M0_k == [0, 4]
        fit_me!(m0)
        fit_me!(m1)
        for f in ZV_FIELDS
            @test getfield(m1, f) == getfield(m0, f)
        end
    end

    @testset "a .bed/.bim SNP count mismatch is a DimensionMismatch" begin
        # before the check: a .bim with fewer lines than the .bed has SNPs silently left the extra SNPs out of the fit;
        # one with more lines ended in a BoundsError
        rng = MersenneTwister(13)
        n = length(d.u)
        dir = zv_write_plink(mktempdir(), [zv_snps(rng, n, 30, 0.05, 0.5), zv_snps(rng, n, 21, 0.05, 0.5)])
        bim = joinpath(dir, "G2.bim")
        lines = readlines(bim)
        for (bimlines, msg) in ((lines[1:20], "G2.bed holds 21 SNPs but G2.bim lists 20"),
                                ([lines; "2\tsnp_2_22\t0\t22\tA\tG"], "G2.bed holds 21 SNPs but G2.bim lists 22"))
            open(io -> foreach(l -> println(io, l), bimlines), bim, "w")
            err = try
                zv_quiet(() -> cvc(d.u, d.δ, d.w, dir, tmp))
                nothing
            catch e
                e
            end
            @test err isa DimensionMismatch
            @test occursin(msg, sprint(showerror, err))
        end
    end

    @testset "a partition left with fewer than 2 SNPs with nonzero variance is an error" begin
        rng = MersenneTwister(3)
        n = length(d.u)
        P = [zv_snps(rng, n, 30, 0.05, 0.5), zv_snps(rng, n, 30, 0.05, 0.5)]
        for (G3, msg) in ((hcat(zv_column(:homA1, n), zv_column(:homA2, n)), "partition 3: 0 of its 2 SNPs"),
                          (hcat(zv_snps(rng, n, 1, 0.1, 0.5), zv_column(:het, n), zv_column(:missing, n)), "partition 3: 1 of its 3 SNPs"))
            dbad = zv_write_plink(mktempdir(), [P; [G3]])
            err = try
                zv_quiet(() -> cvc(d.u, d.δ, d.w, dbad, tmp))
                nothing
            catch e
                e
            end
            @test err isa ArgumentError
            @test occursin("$msg have nonzero variance in the sample; each component needs at least 2", sprint(showerror, err))
        end
    end

    @testset "null trait: no bias from monomorphic SNPs (before the fix: h2k_1 ≈ -β h2e)" begin
        z = zv_null_data()
        n, R = size(z.w, 1), 30
        Random.seed!(1)
        m = @test_logs (:info, zv_message(1, 200, 600)) cvc(randn(z.rng, n), trues(n), z.w, z.dir, tmp; J = 20)
        @test m.M_k == z.Mpoly && m.M0_k == [200, 0, 0]
        pkg, pkg_h2, before, fixed = zeros(R), zeros(R), zeros(R), zeros(R)
        for r in 1:R
            y = randn(z.rng, n)
            Random.seed!(r)
            m = zv_quiet(() -> cvc(y, trues(n), z.w, z.dir, tmp; J = 20))
            fit_me!(m)
            pkg[r], pkg_h2[r] = m.h2k[1], m.h2[]
            before[r] = zv_exact_h2k(z.X, z.Mbim, z.H, y)[1]
            fixed[r] = zv_exact_h2k(z.X, z.Mpoly, z.H, y)[1]
        end
        # the normal equations before the fix are biased (f = 1/3 of partition 1 is monomorphic) ...
        @test zv_z(before) < -10
        @test -0.3 < mean(before) < -0.1
        # ... the fixed ones are not, and the package agrees with the exact solution of the fixed equations
        @test abs(zv_z(fixed)) < 4
        @test abs(zv_z(pkg)) < 4
        @test abs(zv_z(pkg_h2)) < 4
        @test maximum(abs, pkg .- fixed) < 0.01
    end
end
