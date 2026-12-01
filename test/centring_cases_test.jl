isdefined(@__MODULE__, :cf_shift_data) || include("centring_fixtures.jl")

# Tests C and D of v0.3.0, the unchanged path of models other than :tte, and, for model :tte, the genotype side's
# Vy₁⋆ and fit_me!'s check of the trait side that cvc() fixed (decision 96).

# Leurgans synthetic variables in Float64 from the censoring curve (censored_first) of the times t as given
function cf_leurgans64(t, δ, strata = nothing)
    y1, y2 = zeros(length(t)), zeros(length(t))
    if strata === nothing
        kmc = KaplanMeier(t, .!δ; TS = Float64, censored_first = true)
        CVC.synthetic!(y1, y2, t, δ, kmc, CVC.intgrl(kmc), CVC.intgrl2(kmc))
    else
        CVC.synthetic_stratified!(y1, y2, t, δ, strata; TS = Float64)
    end
    y1, y2
end

cf_kmfields(km) = (km.nevents, km.ncensor, km.natrisk, km.survival, km.stderr)

@testset "C. centring keeps the order and the ties of the times" begin
    d = cf_shift_data()
    tmp = mktempdir()
    n = length(d.u)

    @testset "two distinct times that subtracting the mean would merge: an error" begin
        # 0.5 and the next Float64, 0.5 + 2⁻⁵³: for any mean c in [2.5, 8), 0.5 - c is exact and of size [2, 8), where
        # the spacing of Float64 is at least 2⁻⁵¹, so 0.5 + 2⁻⁵³ - c rounds back to 0.5 - c
        u = copy(d.u)
        u[1], u[2] = 0.5, nextfloat(0.5)
        c = sum(u) / n
        @test 2.5 <= c < 8 && u[1] < u[2] && u[1] - c == u[2] - c
        err = try
            cvc(u, d.δ, d.w, d.dir, tmp; J = 20)
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        msg = sprint(showerror, err)
        @test occursin("would not keep their order and ties", msg)
        @test occursin("observations 1 and 2", msg) && occursin("c = $c", msg)
        # no individual time in the message (the project prints none): neither time, nor either centred time
        @test !any(t -> occursin(string(t), msg), (u[1], u[2], u[1] - c, u[2] - c))
        # without the constant among the covariates the times are not centred, and the same times fit
        m = cvc(u, d.δ, d.w[:, 2:3], d.dir, tmp; J = 20)
        @test !m.centred && m.shift == 0.0
    end

    @testset "whole-number ages on the log scale: many ties, all kept" begin
        rng = MersenneTwister(20261202)
        T = clamp.(round.(Int, 58 .+ 7 .* randn(rng, n)), 40, 80)
        C = rand(rng, 50:75, n)
        u, δ = log.(Float64.(min.(T, C))), T .<= C
        @test length(unique(u)) <= 41 && !isempty(intersect(Set(u[δ]), Set(u[.!δ]))) # ties, among them event-censoring
        for strata in (nothing, d.strata)
            Random.seed!(1)
            m = cvc(u, δ, d.w, d.dir, tmp; J = 20, strata = strata)
            @test m.centred && m.shift == sum(u) / n
            uc = u .- m.shift
            @test length(unique(uc)) == length(unique(u)) && sortperm(uc) == sortperm(u) # same ties, same order
            # the censoring curve of the centred times: the same counts and survival as that of u, times moved by c
            kmu = KaplanMeier(u, .!δ; TS = Float64, censored_first = true)
            @test cf_kmfields(m.kmc) == cf_kmfields(kmu)
            @test m.kmc.times == kmu.times .- m.shift
            # synthetic variables: those of u moved by the shift rules (y₁⋆ - c, y₂⋆ - 2c y₁⋆ + c²), to rounding
            y1, y2 = cf_leurgans64(u, δ, strata)
            @test maximum(abs, m.ystar1 .- (y1 .- m.shift)) < 1e-12
            @test maximum(abs, m.ystar2 .- (y2 .- 2m.shift .* y1 .+ m.shift^2)) < 1e-11
            fit_me!(m)
            @test 0 < m.h2[] < 1 && isfinite(m.h2se[])
            # and a shift of the tied times leaves the fit as test A requires
            Random.seed!(1)
            m100 = cvc(u .+ 100, δ, d.w, d.dir, tmp; J = 20, strata = strata)
            fit_me!(m100)
            @test abs(m100.h2[] - m.h2[]) <= 1e-5 && maximum(abs, m100.h2k .- m.h2k) <= 1e-5
            @test abs(m100.h2se[] / m.h2se[] - 1) <= 1e-4
        end
    end
end

@testset "D. covariates that do not span the constant: the times are not centred" begin
    d = cf_explained_data()
    tmp = mktempdir()
    n = length(d.u)
    rng = MersenneTwister(20261203)

    @testset "no intercept: not centred, recorded, and tr(Y⋆V) keeps the mean" begin
        w = randn(rng, n, 2)
        setprecision(BigFloat, 128) do
            m = cvc(d.u, d.δ, w, d.dir, tmp; J = 10, strata = d.strata)
            @test !m.centred && m.shift == 0.0
            # the synthetic variables of the times as given, in Float64, bit for bit
            @test (m.ystar1, m.ystar2) == cf_leurgans64(d.u, d.δ, d.strata)
            @test m.kmc.times == KaplanMeier(d.u, .!d.δ; TS = Float64, censored_first = true).times
            # tr(Y⋆V) with V of the covariates without the constant: the mean of the times stays in it
            y1, y2 = cf_ref_synthetic(d.u, d.δ, d.strata)
            tr = cf_ref_trYstarV(cf_ref_V(w), y1, y2)
            @test abs(m.trYstarV[1] / tr - 1) <= 1e-10
            @test tr > 0.9 * sum(abs2, y1) # nearly all of it is the mean²
            fit_me!(m)
            @test occursin("Times not centred: the covariates neither have a constant column nor span the constant vector", sprint(show, m))
        end
    end

    @testset "no covariates (w = 0): not centred, tr(Y⋆V) = Σ y₂⋆" begin
        m = cvc(d.u, d.δ, zeros(n, 1), d.dir, tmp; J = 10)
        @test !m.centred && m.shift == 0.0
        @test m.trYstarV[1] ≈ sum(m.ystar2) rtol = 1e-14
    end

    @testset "the constant in the span without a column of ones: centred" begin
        a = cf_shift_data()
        tmpa = mktempdir()
        w2 = [a.w[:, 1] .+ a.w[:, 2] a.w[:, 2] a.w[:, 3]] # the same column space as [1 w₂ w₃]
        Random.seed!(1)
        m1 = cvc(a.u, a.δ, a.w, a.dir, tmpa; J = 20)
        Random.seed!(1)
        m2 = cvc(a.u, a.δ, w2, a.dir, tmpa; J = 20)
        @test m1.centred && m2.centred && m1.shift == m2.shift
        @test first(CVC.constant_in_span(Matrix(svd(w2).U), length(a.u)))
        fit_me!(m1)
        fit_me!(m2)
        @test m2.trYstarV[1] ≈ m1.trYstarV[1] rtol = 1e-12
        @test abs(m2.h2[] - m1.h2[]) <= 1e-5 && maximum(abs, m2.h2k .- m1.h2k) <= 1e-5
        # the indicator columns of a grouping, without an intercept, span it too
        g = [d.strata .== l for l in 1:8]
        @test first(CVC.constant_in_span(Matrix(svd(Float64.(reduce(hcat, g))).U), n))
        @test !first(CVC.constant_in_span(Matrix(svd(Float64.(reduce(hcat, g[1:7]))).U), n))
    end
end

@testset "a model other than :tte keeps the v0.2.2 trait side" begin
    d = cf_shift_data()
    tmp = mktempdir()
    Random.seed!(1)
    m = cvc(d.u, d.δ, d.w, d.dir, tmp; J = 20, model = :other)
    @test !m.centred && m.shift == 0.0
    # censoring curve and synthetic variables in Float32 from the times as given
    kmc = KaplanMeier(d.u, .!d.δ; TS = Float32, censored_first = true)
    @test m.kmc isa KaplanMeier{Float64, Float32}
    @test cf_kmfields(m.kmc) == cf_kmfields(kmc) && m.kmc.times == kmc.times
    y1, y2 = zeros(Float32, length(d.u)), zeros(Float32, length(d.u))
    CVC.synthetic!(y1, y2, d.u, d.δ, kmc, CVC.intgrl(kmc), CVC.intgrl2(kmc))
    @test m.ystar1 == y1 && m.ystar2 == y2
    @test m.d == y2 .- y1 .^ 2
    # the genotype side uses y₁⋆ itself (the same array); no copies are kept
    @test m.ystar1_geno === m.ystar1 && isempty(m.ystar_built[1]) && isempty(m.ystar_built[2])
    fit_me!(m)
    # tr(Y⋆V) formed in Float32 at the fit, as in v0.2.2
    t = Vector{Float32}(undef, 1)
    sum!(t, m.ystar2)
    t .= t .- dot(m.H, m.H̃) .- dot(m.ystar1, m.HHtystar1)
    @test m.trYstarV[1] == t[1]
    @test !occursin("Times", sprint(show, m))
    # no refusal when the synthetic variables are changed before the fit: fit_me! recomputes tr(Y⋆V) from them
    Random.seed!(1)
    m = cvc(d.u, d.δ, d.w, d.dir, tmp; J = 20, model = :other)
    m.ystar2 .+= 0.25
    fit_me!(m)
    t = Vector{Float32}(undef, 1)
    sum!(t, m.ystar2)
    t .= t .- dot(m.H, m.H̃) .- dot(m.ystar1, m.HHtystar1)
    @test m.trYstarV[1] == t[1] && m.isfitted[1]
end

@testset "the genotype side receives Vy₁⋆ (model :tte)" begin
    d = cf_shift_data()
    tmp = mktempdir()
    for w in (d.w, d.w[:, 2:3]) # with and without the constant in the span
        m = cvc(d.u, d.δ, w, d.dir, tmp; J = 20)
        F = svd(w)
        H = F.U[:, 1:rank(Diagonal(F.S))]
        @test m.ystar1_geno isa Vector{Float64} && m.ystar1_geno !== m.ystar1
        @test maximum(abs, m.ystar1_geno .- (m.ystar1 .- H * (H' * m.ystar1))) <= 1e-12 # Vy₁⋆
        @test maximum(abs, m.HHtystar1) <= 1e-12 # HHᵀVy₁⋆: zero up to rounding
        @test isequal(m.ystar_built, (m.ystar1, m.ystar2)) && m.ystar_built[1] !== m.ystar1
    end
end

const CF_EST_FIELDS = (:ϕ, :ϕse, :h2, :h2se, :h2k, :h2kse, :Jack, :ϕ_nn, :ϕse_nn, :h2_nn, :h2se_nn, :h2k_nn, :h2kse_nn,
    :Jack_nn)

@testset "fit_me! and the trait side that cvc() fixed (model :tte)" begin
    d = cf_shift_data()
    tmp = mktempdir()
    # a changed y₁⋆ or y₂⋆: an error before any work
    for (name, change!) in (("ystar1", m -> (m.ystar1[1] += 1e-3)), ("ystar2", m -> (m.ystar2[end] *= 1.5)))
        Random.seed!(1)
        m = cvc(d.u, d.δ, d.w, d.dir, tmp; J = 20)
        change!(m)
        err = try
            fit_me!(m)
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        msg = sprint(showerror, err)
        @test occursin("m.$name differs from the values cvc() computed", msg)
        @test occursin("tr(Y⋆V)", msg) && occursin("build a new object with cvc()", msg)
        @test !m.isfitted[1] && !m.sums_dirty[1] && iszero(m.L̃_0) && iszero(m.U_0) # nothing was computed
    end
    # an untouched object fits twice in a row with identical results (the second fit starts its sums from zero)
    Random.seed!(1)
    m = cvc(d.u, d.δ, d.w, d.dir, tmp; J = 20)
    r1 = fit_me!(m)
    e1 = [copy(getfield(m, f)) for f in CF_EST_FIELDS]
    r2 = fit_me!(m)
    @test r2 == r1
    @test [getfield(m, f) for f in CF_EST_FIELDS] == e1
end

cf_estimates(m) = [copy(getfield(m, f)) for f in CF_EST_FIELDS]

@testset "a second fit of a model other than :tte equals the first" begin
    d = cf_shift_data()
    tmp = mktempdir()
    Random.seed!(1)
    m = cvc(d.u, d.δ, d.w, d.dir, tmp; J = 20, model = :other)
    r1 = fit_me!(m)
    e1 = cf_estimates(m)
    r2 = fit_me!(m)
    @test r2 == r1
    @test cf_estimates(m) == e1
end

# An interrupted fit_me! call, emulated with the steps it takes: begin_fit!, then add_block! for each block of each
# partition in turn; nblocks blocks are done when the call stops
function cf_interrupted_fit!(m, nblocks)
    CVC.begin_fit!(m)
    done = 0
    for k in 1:m.K
        wa = CVC.working_array(m, k)
        for j in 1:m.J
            done == nblocks && return m
            CVC.add_block!(m, wa, k, j, false)
            done += 1
        end
    end
    m
end

@testset "a fit after an interrupted one equals a fit of a fresh object (every model)" begin
    d = cf_shift_data()
    tmp = mktempdir()
    n = length(d.u)
    fresh(w, model) = (Random.seed!(1); cvc(d.u, d.δ, w, d.dir, tmp; J = 20, model = model))
    for model in (:tte, :other)
        # (a) a call interrupted in the first block after update_F̃!, before update_Ṽ! and update_U!. With w = 0 the only
        # sum it leaves is F̃_0 (L̃, R̃, S̃ and Ṽ stay exactly zero); with an intercept only, L̃_0 is a rounding residue.
        for w in (zeros(n, 1), ones(n, 1))
            ref = fresh(w, model)
            fit_me!(ref)
            m = fresh(w, model)
            CVC.begin_fit!(m)
            wa = CVC.working_array(m, 1)
            CVC.update_Xₖʲ!(m, wa, 1, 1, false)
            CVC.update_L̃!(m, wa, 1, 1, false)
            CVC.update_R̃!(m, wa, 1, 1, false)
            CVC.update_S̃!(m, wa, 1, 1)
            CVC.update_F̃!(m, wa, 1, 1, false)
            @test !iszero(m.F̃_0) && iszero(m.U_0) && !m.isfitted[1]
            fit_me!(m)
            @test cf_estimates(m) == cf_estimates(ref)
        end
        # (b) a first call interrupted inside its loop (partition 1 and 5 blocks of partition 2), then a second call
        # interrupted inside its reset after zeroing the sums of blocks 1-3. Before decision 97 the reset zeroed L̃_0
        # and U_0 first, which left a state with no completed fit and both at zero: emulated as well.
        ref = fresh(d.w, model)
        fit_me!(ref)
        for zero_full_sample_first in (false, true)
            m = fresh(d.w, model)
            cf_interrupted_fit!(m, m.J + 5)
            if zero_full_sample_first
                fill!(m.L̃_0, 0)
                fill!(m.U_0, 0)
            end
            for j in 1:3
                CVC.zero_block_sums!(m, j)
            end
            @test m.sums_dirty[1] && !m.isfitted[1] && !iszero(m.Q̃_kj_array[m.J])
            zero_full_sample_first && @test iszero(m.L̃_0) && iszero(m.U_0)
            fit_me!(m)
            @test cf_estimates(m) == cf_estimates(ref)
        end
    end
end

@testset "a time that is not finite: the error names the observation, not the value" begin
    d = cf_shift_data()
    tmp = mktempdir()
    for bad in (Inf, -Inf, NaN)
        u = copy(d.u)
        u[17] = bad
        err = try
            cvc(u, d.δ, d.w, d.dir, tmp; J = 20)
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        msg = sprint(showerror, err)
        @test occursin("time 17 is not finite", msg)
        @test !occursin(string(bad), msg) && !occursin("Inf", msg) && !occursin("NaN", msg)
    end
end

@testset "a call marks the object not fitted until it completes (every model)" begin
    d = cf_shift_data()
    tmp = mktempdir()
    for model in (:tte, :other)
        Random.seed!(1)
        m = cvc(d.u, d.δ, d.w, d.dir, tmp; J = 20, model = model)
        fit_me!(m)
        @test m.isfitted[1]
        cf_interrupted_fit!(m, 5) # a refit that stops after 5 blocks
        @test !m.isfitted[1]
        @test_logs (:warn, "The model has not been fit.") sprint(show, m)
        fit_me!(m) # a completed refit
        @test m.isfitted[1]
        @test occursin("Censored variance component model", sprint(show, m))
        if model == :tte # a refused call leaves the object as it was: still fitted, its sums still marked used
            m.ystar1[1] += 1e-3
            @test_throws ArgumentError fit_me!(m)
            @test m.isfitted[1] && m.sums_dirty[1]
        end
    end
end

@testset "the checks of the times run before any genotype file is read (model :tte)" begin
    d = cf_shift_data()
    nogeno = mktempdir() # no genotype files: reading the first one (G1.fam, by get_N) would throw an AssertionError
    tmp = mktempdir()
    @test_throws AssertionError cvc(d.u, d.δ, d.w, nogeno, tmp; J = 20) # valid times: the genotypes are read next
    for (change!, msg) in ((u -> (u[17] = NaN), "time 17 is not finite"),
                           (u -> (u[1] = 0.5; u[2] = nextfloat(0.5)), "would not keep their order and ties"))
        u = copy(d.u)
        change!(u)
        err = try
            cvc(u, d.δ, d.w, nogeno, tmp; J = 20)
            nothing
        catch e
            e
        end
        @test err isa ArgumentError && occursin(msg, sprint(showerror, err))
    end
    @test isempty(readdir(tmp)) # and no working directory was made
end

@testset "an explicit intercept that the span test misses: the times are centred" begin
    d = cf_shift_data()
    tmp = mktempdir()
    n = length(d.u)
    # w = [1 x x² x³], x = 2010 + 5 randn: condition number about 2e17; the SVD keeps rank 3 of 4, and the constant's
    # residual on that basis (4.3e-8 here) exceeds 1e-8, so the span test alone misses the column of ones
    x = 2010 .+ 5 .* randn(MersenneTwister(20261204), n)
    w = [ones(n) x x .^ 2 x .^ 3]
    F = svd(w)
    r = rank(Diagonal(F.S))
    inspan, rel = CVC.constant_in_span(F.U[:, 1:r], n)
    @test r == 3 && !inspan && rel > CVC.CONSTANT_IN_SPAN_RTOL
    @test CVC.has_constant_column(w) && !CVC.has_constant_column(w[:, 2:4]) && !CVC.has_constant_column(zeros(n, 2))
    # cvc() reports the rank below the column count, for every model (and nothing else changes)
    rankmsg = "cvc: w has 4 columns but numerical rank 3; the fit uses the 3 directions with the largest singular " *
        "values and drops 1"
    @test_logs (:info, rankmsg) cvc(d.u, d.δ, w, d.dir, tmp; J = 20, model = :other)
    Random.seed!(1)
    m = @test_logs (:info, rankmsg) cvc(d.u, d.δ, w, d.dir, tmp; J = 20)
    @test m.centred && m.shift == sum(d.u) / n
    fit_me!(m)
    @test occursin("Times centred at their mean", sprint(show, m))
    # the truncated basis leaves V1 ≠ 0, so without centring the level of the times leaks into the fit (times + 1e4:
    # h2 moved by 3.4e-5 in the review); centred, times shifted by 1e4 give the same estimates, to test A's tolerances
    Random.seed!(1)
    m4 = @test_logs (:info, rankmsg) cvc(d.u .+ 1e4, d.δ, w, d.dir, tmp; J = 20)
    fit_me!(m4)
    @test m4.centred
    @test abs(m4.h2[] - m.h2[]) <= 1e-5 && maximum(abs, m4.h2k .- m.h2k) <= 1e-5
    @test abs(m4.h2se[] / m.h2se[] - 1) <= 1e-4 && maximum(abs, m4.h2kse ./ m.h2kse .- 1) <= 1e-4
end

# Tolerances of the next two tests: test A's, for the same reason. The two fits compared differ only in how the Float32
# genotype side rounds and sums the same quantities, which moves the estimates by well under 1e-6 and the jackknife
# standard errors by under 1e-5 of their value.
const CF_TOL_ROUND_EST = 1e-5 # absolute, h2 and h2k
const CF_TOL_ROUND_SE = 1e-4  # relative, h2se and h2kse

@testset "Float32 times against the same times in Float64 (model :tte)" begin
    d = cf_shift_data()
    tmp = mktempdir()
    u32 = Float32.(d.u)
    for strata in (nothing, d.strata)
        Random.seed!(1)
        a = cvc(u32, d.δ, d.w, d.dir, tmp; J = 20, strata = strata)
        Random.seed!(1)
        b = cvc(Float64.(u32), d.δ, d.w, d.dir, tmp; J = 20, strata = strata)
        # the trait side is computed in Float64 from the same values: identical, with Float64 censoring-curve times
        @test a.centred && b.centred && a.shift == b.shift
        @test eltype(a.kmc.times) == Float64 && a.kmc.times == b.kmc.times && a.kmc.survival == b.kmc.survival
        @test a.trYstarV == b.trYstarV
        # the genotype side receives Vy₁⋆ in the element type of the times: rounded to Float32 here
        @test eltype(a.ystar1_geno) == Float32 && a.ystar1_geno == Float32.(b.ystar1_geno)
        fit_me!(a)
        fit_me!(b)
        # not bit-identical: Vy₁⋆ rounded to Float32, and Float32 BLAS sums in place of the mixed Float32-Float64 ones
        # (measured: 1.3e-7 for the estimates, 4.2e-6 relative for the standard errors)
        @test abs(a.h2[] - b.h2[]) <= CF_TOL_ROUND_EST && maximum(abs, a.h2k .- b.h2k) <= CF_TOL_ROUND_EST
        @test abs(a.h2se[] / b.h2se[] - 1) <= CF_TOL_ROUND_SE && maximum(abs, a.h2kse ./ b.h2kse .- 1) <= CF_TOL_ROUND_SE
    end
end

@testset "sla = true against sla = false (model :tte)" begin
    d = cf_shift_data()
    tmp = mktempdir()
    for strata in (nothing, d.strata)
        Random.seed!(1)
        a = cvc(d.u, d.δ, d.w, d.dir, tmp; J = 20, strata = strata)
        Random.seed!(1)
        b = cvc(d.u, d.δ, d.w, d.dir, tmp; J = 20, strata = strata)
        fit_me!(a; sla = true)
        fit_me!(b)
        # the same genotype products, summed in other orders by SnpLinAlg's kernels (measured: 2.2e-8 for the
        # estimates, about 1e-6 relative for the standard errors)
        @test abs(a.h2[] - b.h2[]) <= CF_TOL_ROUND_EST && maximum(abs, a.h2k .- b.h2k) <= CF_TOL_ROUND_EST
        @test abs(a.h2se[] / b.h2se[] - 1) <= CF_TOL_ROUND_SE && maximum(abs, a.h2kse ./ b.h2kse .- 1) <= CF_TOL_ROUND_SE
    end
end
