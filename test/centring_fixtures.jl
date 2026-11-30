using CVC, Test, Random, LinearAlgebra, Statistics, Logging

# Simulated data and references for the tests of v0.2.3 (centring of the times and the Float64 trait side of model
# :tte): centring_test.jl (tests A and B) and centring_cases_test.jl (tests C, D and other models). All data are
# synthetic and written to temporary directories.

# PLINK .bed genotype codes (SnpArrays convention): 0x00 homozygous A1, 0x02 heterozygous, 0x03 homozygous A2
const CF_CODE = (0x00, 0x02, 0x03) # additive genotype 0, 1, 2

# n × M genotype codes, the MAF of each SNP drawn from (lo, hi), no missing genotypes
function cf_snps(rng, n, M, lo, hi)
    G = Matrix{UInt8}(undef, n, M)
    for j in 1:M
        p = lo + (hi - lo) * rand(rng)
        for i in 1:n
            G[i, j] = CF_CODE[(rand(rng) < p) + (rand(rng) < p) + 1]
        end
    end
    any(j -> length(unique(G[:, j])) < 2, 1:M) && error("a drawn SNP is not polymorphic")
    G
end

function cf_pack(codes::AbstractVector{UInt8})
    col = zeros(UInt8, (length(codes) + 3) >> 2)
    for (i, c) in enumerate(codes)
        col[(i + 3) >> 2] |= c << (((i - 1) & 0x03) << 1)
    end
    col
end

# G1.bed/.bim/.fam, ..., GK.bed/.bim/.fam in dir, one partition per genotype matrix
function cf_write_plink(dir, Gs)
    n = size(Gs[1], 1)
    for (k, G) in enumerate(Gs)
        open(joinpath(dir, "G$k.bed"), "w") do io
            write(io, UInt8[0x6c, 0x1b, 0x01])
            foreach(c -> write(io, cf_pack(c)), eachcol(G))
        end
        open(io -> foreach(j -> println(io, "$k\tsnp_$(k)_$(j)\t0\t$(j)\tA\tG"), 1:size(G, 2)), joinpath(dir, "G$k.bim"), "w")
        open(io -> foreach(i -> println(io, "$i\t$i\t0\t0\t0\t-9"), 1:n), joinpath(dir, "G$k.fam"), "w")
    end
    dir
end

# Standardized additive genotypes in Float64, as the package standardizes them (no missing genotypes here): centred by
# the mean, scaled by the root mean square over the n people
function cf_dense(G)
    X = [c == 0x00 ? 0.0 : c == 0x02 ? 1.0 : 2.0 for c in G]
    X .-= mean(X; dims = 1)
    X ./= sqrt.(sum(abs2, X; dims = 1) ./ size(X, 1))
    X
end

cf_quiet(f) = with_logger(f, NullLogger())

# The constant subtracted by cvc() (0.0 on versions before v0.2.3, which did not centre)
cf_shift(m) = hasfield(typeof(m), :shift) ? m.shift : 0.0

# Test A data. n = 2,000; K = 3 partitions of 300, 250 and 200 SNPs; covariates intercept + 2 normal; log time
# y = 4.2 + 0.05 (w₂ - w₃) + 0.25 (√0.4 g + √0.6 e), independent censoring log C ~ N(4.35, 0.25²) (about 30% censored);
# strata: 3 random levels.
function cf_shift_data()
    rng = MersenneTwister(20261130)
    n = 2000
    Gs = [cf_snps(rng, n, 300, 0.05, 0.5), cf_snps(rng, n, 250, 0.05, 0.5), cf_snps(rng, n, 200, 0.05, 0.5)]
    X = reduce(hcat, cf_dense.(Gs))
    g = X * (randn(rng, size(X, 2)) .* (rand(rng, size(X, 2)) .< 0.2))
    w = [ones(n) randn(rng, n, 2)]
    y = 4.2 .+ 0.05 .* (w[:, 2] .- w[:, 3]) .+ 0.25 .* (sqrt(0.4) .* (g .- mean(g)) ./ std(g) .+ sqrt(0.6) .* randn(rng, n))
    c = 4.35 .+ 0.25 .* randn(rng, n)
    (u = min.(y, c), δ = y .<= c, w = w, strata = rand(rng, 1:3, n), dir = cf_write_plink(mktempdir(), Gs))
end

# Test B data: covariates that explain a share s = 0.999 of the centred y₁⋆. n = 800 in 8 groups of 100; K = 2
# partitions of 300 and 200 SNPs; covariates intercept + indicators of groups 2-8; strata = the groups. The group shifts
# the event and the censoring time alike (as a birth cohort shifts the age at onset and the age at the end of
# follow-up): log T = 4 + λγ_group + σ (√0.5 g + √0.5 e) and log C = 4 + λγ_group + σ (0.4 + 0.5 ζ) (about 30%
# censored), σ = 0.005 (a trait the covariates almost determine, like log age at a visit). Within a stratum the Leurgans
# y₁⋆ is then λγ_group + the Leurgans transform of σ min(…, …), which does not depend on λ, so s is a known function of
# λ; λ solves s = 0.999.
function cf_explained_data(s = 0.999; σ = 0.005)
    rng = MersenneTwister(20261201)
    n, ng = 800, 8
    Gs = [cf_snps(rng, n, 300, 0.05, 0.5), cf_snps(rng, n, 200, 0.05, 0.5)]
    X = [cf_dense(G) for G in Gs]
    Xall = reduce(hcat, X)
    g = Xall * (randn(rng, size(Xall, 2)) .* (rand(rng, size(Xall, 2)) .< 0.3))
    group = repeat(1:ng, inner = n ÷ ng)
    w = [ones(n) [group[i] == l for i in 1:n, l in 2:ng]]
    γ = randn(rng, ng)
    r = σ .* (sqrt(0.5) .* (g .- mean(g)) ./ std(g) .+ sqrt(0.5) .* randn(rng, n))
    κ = σ .* (0.4 .+ 0.5 .* randn(rng, n))
    v = min.(r, κ)
    δ = r .<= κ
    # synthetic variables of v within the groups: the within-group part of y₁⋆, whatever λ
    a1, a2 = zeros(n), zeros(n)
    CVC.synthetic_stratified!(a1, a2, v, δ, group; TS = Float64)
    # s(λ) = B(λ) / (B(λ) + S) with S the within-group sum of squares of a1 and B(λ) the between-group sum of squares
    # of λγ_group + mean_group(a1): a quadratic in λ
    am = [mean(a1[group .== l]) for l in 1:ng]
    S = sum(abs2, a1 .- am[group])
    dγ, da = γ .- mean(γ[group]), am .- mean(am[group])
    ns = n ÷ ng
    qa, qb, qc = ns * sum(abs2, dγ), 2ns * sum(dγ .* da), ns * sum(abs2, da) - s / (1 - s) * S
    λ = (-qb + sqrt(qb^2 - 4qa * qc)) / (2qa)
    u = 4.0 .+ λ .* γ[group] .+ v
    (u = u, δ = δ, w = w, strata = group, X = X, M = [size(x, 2) for x in X], λ = λ,
     dir = cf_write_plink(mktempdir(), Gs))
end

# Reference synthetic variables by the definition, in BigFloat from the times as given (not centred): Kaplan–Meier
# curve of the censoring times (censored_first) and Leurgans y₁⋆, y₂⋆, within strata when given
function cf_ref_synthetic(u, δ, strata)
    ub = BigFloat.(u)
    y1, y2 = Vector{BigFloat}(undef, length(u)), Vector{BigFloat}(undef, length(u))
    if strata === nothing
        kmc = KaplanMeier(ub, .!δ; TS = BigFloat, censored_first = true)
        CVC.synthetic!(y1, y2, ub, δ, kmc, CVC.intgrl(kmc), CVC.intgrl2(kmc))
    else
        CVC.synthetic_stratified!(y1, y2, ub, δ, Vector{Int}(indexin(strata, unique(strata))); TS = BigFloat)
    end
    y1, y2
end

# V = I - W(WᵀW)⁻¹Wᵀ in BigFloat, built explicitly (W of full column rank); for W = 0 (no covariates), V = I
function cf_ref_V(w)
    n = size(w, 1)
    Vb = Matrix{BigFloat}(I, n, n)
    iszero(w) && return Vb
    Wb = BigFloat.(w)
    Vb .-= Wb * (inv(Wb' * Wb) * Wb')
    Vb
end

# tr(Y⋆V) = y₁⋆ᵀVy₁⋆ + Σᵢ dᵢ Vᵢᵢ, Y⋆ = y₁⋆y₁⋆ᵀ + D, D = diag(y₂⋆ - y₁⋆²), all in BigFloat
cf_ref_trYstarV(Vb, y1, y2) = dot(y1, Vb * y1) + sum((y2 .- y1 .^ 2) .* diag(Vb))

# Reference estimates by the definition (Float64, from the BigFloat V, y₁⋆ and y₂⋆), with the random probes Z of the
# fit (the package estimates the traces tr(VKₖVKₗ) with them): Kₖ = XₖXₖᵀ/Mₖ, normal equations
# T[k, l] = tr(ZᵀVKₖVKₗZ)/B (k ≥ l, symmetric), T[k, K+1] = tr(VKₖ), T[K+1, K+1] = tr(V),
# r[k] = tr(VKₖVY⋆) = (Vy₁⋆)ᵀKₖ(Vy₁⋆) + Σᵢ dᵢ (VKₖV)ᵢᵢ, r[K+1] = tr(Y⋆V). Returns ϕ, h2k (K genetic + environmental), h2.
function cf_ref_estimates(Vb, y1, y2, X, M, Z)
    K, n, B = length(X), size(Vb, 1), size(Z, 2)
    V = Float64.(Vb)
    vy = Float64.(Vb * y1)
    dd = Float64.(y2 .- y1 .^ 2)
    Kk = [X[k] * X[k]' ./ M[k] for k in 1:K]
    VKV = [V * Kk[k] * V for k in 1:K]
    Z = Float64.(Z)
    T = zeros(K + 1, K + 1)
    for l in 1:K, k in l:K
        T[k, l] = T[l, k] = dot(Z, VKV[k] * (Kk[l] * Z)) / B
    end
    for k in 1:K
        T[k, K + 1] = T[K + 1, k] = tr(V * Kk[k])
    end
    T[K + 1, K + 1] = tr(V)
    r = [[dot(vy, Kk[k] * vy) + dot(dd, diag(VKV[k])) for k in 1:K]; Float64(cf_ref_trYstarV(Vb, y1, y2))]
    ϕ = T \ r
    (ϕ = ϕ, h2k = ϕ ./ sum(ϕ), h2 = sum(ϕ[1:K]) / sum(ϕ))
end
