using CVC, Test, Random, Statistics, DelimitedFiles

# Tests of the censoring Kaplan–Meier curve when event and censoring times tie. The data define δ = 1{T ≤ C}: a time at
# which the event and the censoring coincide is an event. CVC estimates G(t) = P(C > t) by the Kaplan–Meier curve of ỹ
# with the status flipped (the censorings are its events). A censoring at t is observed only for someone with C ≥ t and
# T > t, so the events at t (T = t ≤ C) are not at risk of an observed censoring at t and leave the risk set first:
# KaplanMeier(ỹ, .!δ; censored_first = true). Before the fix they stayed in it (the default convention, right for the
# curve of T), the hazard of C at a tied time t came out as the true one × (1 − λ_T(t)), the censoring curve too high
# after every tied time and the Leurgans synthetic variables too small for the later observations.
const KT_DATADIR = normpath(joinpath(@__DIR__, "..", "data"))

kt_fields(km) = (km.times, km.nevents, km.ncensor, km.natrisk, km.survival, km.stderr)

# Leurgans synthetic variables (those of cvc()) from the censoring curve kmc
function kt_leurgans(ỹ, δ, kmc)
    y1 = Vector{eltype(kmc.survival)}(undef, length(ỹ))
    y2 = similar(y1)
    CVC.synthetic!(y1, y2, ỹ, δ, kmc, CVC.intgrl(kmc), CVC.intgrl2(kmc))
    y1, y2
end

kt_hasties(ỹ, δ) = !isempty(intersect(Set(ỹ[δ]), Set(ỹ[.!δ])))

# Events in whole years, censoring in whole months, on the log scale (as in the UK Biobank fits): many ties
function kt_tied_data(rng, n)
    T = 12.0 .* clamp.(floor.(Int, 26 .+ 5 .* randn(rng, n)), 14, 45)
    C = Float64.(rand(rng, 240:600, n))
    log.(min.(T, C)), T .<= C
end

@testset "censoring Kaplan–Meier curve with tied event and censoring times" begin
    @testset "hand-computed example" begin
        #   ỹ  1  2  2  2  3  3  4  4  5  6
        #   δ  0  1  0  0  1  0  0  1  1  0
        # At risk of a censoring at t: ỹ ≥ t, less the events (δ = 1) at t.
        #   t = 1: 1 censoring of 10 at risk           Ĝ = 9/10
        #   t = 2: 2 of 9 - 1 = 8                      Ĝ = 9/10 · 6/8 = 0.675
        #   t = 3: 1 of 6 - 1 = 5                      Ĝ = 0.675 · 4/5 = 0.54
        #   t = 4: 1 of 4 - 1 = 3                      Ĝ = 0.54 · 2/3 = 0.36
        #   t = 5: an event only, no jump; t = 6: the largest time, whose jump is never applied: Ĝ = 0.36
        # The events tied at t count in ncensor of the time before t. The old convention kept them at risk:
        # natrisk 10, 9, 6, 4 and Ĝ = 9/10 · 7/9 · 5/6 · 3/4 = 0.4375 at t = 4.
        ỹ = [1.0, 2, 2, 2, 3, 3, 4, 4, 5, 6]
        δ = Bool[0, 1, 0, 0, 1, 0, 0, 1, 1, 0]
        kmc = KaplanMeier(ỹ, .!δ; censored_first = true)
        @test kmc.times == [1.0, 2, 3, 4, 6]
        @test kmc.nevents == [1, 2, 1, 1, 1]
        @test kmc.natrisk == [10, 8, 5, 3, 1]
        @test kmc.ncensor == [1, 1, 1, 1, 0]
        @test kmc.survival ≈ [0.9, 0.675, 0.54, 0.36, 0.36] rtol = 1e-14
        gw = cumsum([1 / (10 * 9), 2 / (8 * 6), 1 / (5 * 4), 1 / (3 * 2)])
        @test kmc.stderr ≈ sqrt.([gw; gw[end]]) rtol = 1e-14
        @test [CVC.survival(kmc, t) for t in (0.5, 1, 1.5, 2, 3.5, 4, 5, 6, 7)] ≈
              [1, 0.9, 0.9, 0.675, 0.54, 0.36, 0.36, 0.36, 0.36] rtol = 1e-14
        # Leurgans y1 of the event at ỹ = 5: ỹ + ∫ (1/Ĝ - 1) over [1, 5]
        y1, y2 = kt_leurgans(ỹ, δ, kmc)
        @test y1[9] ≈ 5 + (1 / 0.9 - 1) + (1 / 0.675 - 1) + (1 / 0.54 - 1) + (1 / 0.36 - 1) rtol = 1e-14
        @test y2[9] ≈ 25 + (1 / 0.9 - 1) * 3 + (1 / 0.675 - 1) * 5 + (1 / 0.54 - 1) * 7 + (1 / 0.36 - 1) * 9 rtol = 1e-14
        # the default convention is unchanged (and is the old curve)
        kold = KaplanMeier(ỹ, .!δ)
        @test kt_fields(kold) == kt_fields(KaplanMeier(ỹ, .!δ; censored_first = false))
        @test kold.natrisk == [10, 9, 6, 4, 1]
        @test kold.ncensor == [0, 1, 1, 2, 0]
        @test kold.survival ≈ [0.9, 0.7, 7 / 12, 0.4375, 0.4375] rtol = 1e-14

        # ties at the first and at the largest time: the event tied with the first censoring time leaves the risk set
        # and is not counted in ncensor; at the largest time (jump not applied) the tied event counts in ncensor[end - 1]
        kmc = KaplanMeier([1.0, 1, 2, 3, 3], .!Bool[1, 0, 0, 1, 0]; censored_first = true)
        @test kmc.times == [1.0, 2, 3]
        @test kmc.nevents == [1, 1, 1]
        @test kmc.natrisk == [4, 3, 1]
        @test kmc.ncensor == [0, 1, 0]
        @test kmc.survival ≈ [0.75, 0.5, 0.5] rtol = 1e-14
        kold = KaplanMeier([1.0, 1, 2, 3, 3], .!Bool[1, 0, 0, 1, 0])
        @test (kold.natrisk, kold.ncensor) == ([5, 3, 2], [1, 0, 1])
        @test kold.survival ≈ [0.8, 1.6 / 3, 1.6 / 3] rtol = 1e-14
        # no tie, an event at the largest time: both conventions agree in every field
        for (t, s) in (([1.0, 2, 3], Bool[1, 1, 0]), ([1.0, 2, 2, 3], Bool[1, 1, 1, 0]), ([2.0, 1, 3, 3], Bool[1, 1, 0, 0]))
            @test kt_fields(KaplanMeier(t, s; censored_first = true)) == kt_fields(KaplanMeier(t, s))
        end
    end

    @testset "full cross of whole-year event times and monthly censoring times: exact" begin
        # Every pair (T, C) once, T = 12 × 14, ..., 12 × 45 months and C = 240, ..., 600 months, so T and C are
        # independent in the empirical distribution; ỹ = log min(T, C), δ = 1{T ≤ C}, and every T ≥ 240 ties with a
        # censoring time. With TS = Float64 the corrected censoring curve is the empirical survival of C wherever a
        # censoring can be observed (C < 540 = max T), so for every T the mean of the Leurgans y1 over C is log T
        # exactly, and that of y2 is (log T)².
        Ts, Cs = 12.0 .* (14:45), Float64.(240:600)
        T = repeat(Ts, inner = length(Cs))
        C = repeat(Cs, outer = length(Ts))
        ỹ, δ = log.(min.(T, C)), T .<= C
        cs = 240.0:539.0
        Gerr(km) = maximum(abs, [CVC.survival(km, log(c)) - count(>(c), Cs) / length(Cs) for c in cs])
        moment_err(y, f) = maximum(abs, [mean(y[T .== t]) - f(log(t)) for t in Ts])
        kmc = KaplanMeier(ỹ, .!δ; censored_first = true)
        @test kmc.times == [log.(cs); log(540.0)]
        @test Gerr(kmc) < 1e-13
        y1, y2 = kt_leurgans(ỹ, δ, kmc)
        @test moment_err(y1, identity) < 1e-12
        @test moment_err(y2, abs2) < 1e-11
        # the package's stratified path builds the same curve
        z1, z2 = similar(y1), similar(y2)
        CVC.synthetic_stratified!(z1, z2, ỹ, δ, ones(Int, length(ỹ)))
        @test z1 == y1 && z2 == y2
        # the old convention fails: Ĝ is too high after the tied times (by 4.8e-3 at 528 months, where P(C > t) = 0.2)
        # and y1 too small for late T (by 3e-3 at T = 45 years)
        kold = KaplanMeier(ỹ, .!δ)
        o1, o2 = kt_leurgans(ỹ, δ, kold)
        @test Gerr(kold) > 1e-3
        @test moment_err(o1, identity) > 1e-3
        @test moment_err(o2, abs2) > 1e-2
        @test mean(o1[T .== 540]) < log(540) - 2e-3
    end

    @testset "no ties: identical to the old convention" begin
        rng = MersenneTwister(20261110)
        n = 4000
        T, C = exp.(3 .+ 0.5 .* randn(rng, n)), exp.(3.2 .+ 0.6 .* randn(rng, n))
        ỹ, δ = min.(T, C), T .<= C
        @test allunique(ỹ)
        for TS in (Float64, Float32)
            kmc = KaplanMeier(ỹ, .!δ; TS = TS, censored_first = true)
            kold = KaplanMeier(ỹ, .!δ; TS = TS)
            @test kt_fields(kmc) == kt_fields(kold)
            @test CVC.intgrl(kmc) == CVC.intgrl(kold) && CVC.intgrl2(kmc) == CVC.intgrl2(kold)
            @test kt_leurgans(ỹ, δ, kmc) == kt_leurgans(ỹ, δ, kold)
        end
        codes = rand(rng, 1:3, n)
        z1, z2 = zeros(n), zeros(n)
        CVC.synthetic_stratified!(z1, z2, ỹ, δ, codes)
        for s in 1:3
            idx = findall(==(s), codes)
            @test (z1[idx], z2[idx]) == kt_leurgans(ỹ[idx], δ[idx], KaplanMeier(ỹ[idx], .!δ[idx]))
        end

        # cvc() on the example data in data/ (no ties): the censoring curve and the synthetic variables are those of
        # the old convention bit for bit. The fit reads the censoring curve only through ystar1 and ystar2 (and keeps
        # kmc, cec and cec2), so its estimates are those of the old convention too. Since v0.3.0 cvc() builds them in
        # Float64 from the times centred at their mean (the covariates include an intercept), uc below.
        u = vec(readdlm(joinpath(KT_DATADIR, "u.txt")))
        δ = Bool.(vec(readdlm(joinpath(KT_DATADIR, "delta.txt"))))
        w = readdlm(joinpath(KT_DATADIR, "w.txt"))
        N = length(u)
        @test !kt_hasties(u, δ)
        tmp = mktempdir()
        m = cvc(u, δ, w, KT_DATADIR, tmp; J = 10)
        @test m.centred
        uc = u .- m.shift
        kold = KaplanMeier(uc, .!δ; TS = Float64)
        @test kt_fields(m.kmc) == kt_fields(kold)
        @test m.cec == CVC.intgrl(kold) && m.cec2 == CVC.intgrl2(kold)
        @test (m.ystar1, m.ystar2) == kt_leurgans(uc, δ, kold)
        lev = rand(MersenneTwister(7), 1:3, N)
        m = cvc(u, δ, w, KT_DATADIR, tmp; J = 10, strata = lev)
        for s in 1:3
            idx = findall(==(s), lev)
            @test (m.ystar1[idx], m.ystar2[idx]) == kt_leurgans(uc[idx], δ[idx], KaplanMeier(uc[idx], .!δ[idx]; TS = Float64))
        end
    end

    @testset "tied data: the old convention with the censored times moved up by 1e-9" begin
        ỹ, δ = kt_tied_data(MersenneTwister(20261111), 20_000)
        ỹε = ỹ .+ 1e-9 .* .!δ
        @test kt_hasties(ỹ, δ) && !kt_hasties(ỹε, δ)
        for TS in (Float64, Float32)
            kmc = KaplanMeier(ỹ, .!δ; TS = TS, censored_first = true)
            kε = KaplanMeier(ỹε, .!δ; TS = TS)
            @test kt_fields(kmc)[2:end] == kt_fields(kε)[2:end]         # every field but the times, bit for bit
            @test all(d -> d == 0 || abs(d - 1e-9) < 1e-13, kε.times .- kmc.times)
            @test kt_fields(kmc) != kt_fields(KaplanMeier(ỹ, .!δ; TS = TS))
        end
        kmc = KaplanMeier(ỹ, .!δ; censored_first = true)
        y1, y2 = kt_leurgans(ỹ, δ, kmc)
        e1, e2 = kt_leurgans(ỹε, δ, KaplanMeier(ỹε, .!δ))
        @test maximum(abs, y1 .- e1) < 1e-6 && maximum(abs, y2 .- e2) < 1e-6
        o1, o2 = kt_leurgans(ỹ, δ, KaplanMeier(ỹ, .!δ))
        @test maximum(abs, o1 .- e1) > 1e-3                            # the old convention on the original data
        # stratified: the corrected curves on the original data against the curves of the shifted data
        codes = rand(MersenneTwister(5), 1:3, length(ỹ))
        z1, z2, f1, f2 = (zeros(length(ỹ)) for _ in 1:4)
        CVC.synthetic_stratified!(z1, z2, ỹ, δ, codes)
        CVC.synthetic_stratified!(f1, f2, ỹε, δ, codes)
        @test maximum(abs, z1 .- f1) < 1e-6 && maximum(abs, z2 .- f2) < 1e-6
    end

    @testset "cvc() on tied data: the marginal and the stratified curves use the convention" begin
        w = readdlm(joinpath(KT_DATADIR, "w.txt"))
        N = size(w, 1)
        u, δ = kt_tied_data(MersenneTwister(20261112), N)
        @test kt_hasties(u, δ)
        tmp = mktempdir()
        Random.seed!(1)
        m = cvc(u, δ, w, KT_DATADIR, tmp; J = 10)
        # since v0.3.0 the curve is built in Float64 from the times centred at their mean, which keeps their ties
        @test m.centred
        uc = u .- m.shift
        @test length(unique(uc)) == length(unique(u)) && kt_hasties(uc, δ)
        kmc = KaplanMeier(uc, .!δ; TS = Float64, censored_first = true)
        @test kt_fields(m.kmc) == kt_fields(kmc)
        @test kt_fields(m.kmc) != kt_fields(KaplanMeier(uc, .!δ; TS = Float64))
        @test m.cec == CVC.intgrl(kmc) && m.cec2 == CVC.intgrl2(kmc)
        @test (m.ystar1, m.ystar2) == kt_leurgans(uc, δ, kmc)
        Random.seed!(1)
        m1 = cvc(u, δ, w, KT_DATADIR, tmp; J = 10, strata = fill("all", N))
        @test m1.ystar1 == m.ystar1 && m1.ystar2 == m.ystar2
        lev = rand(MersenneTwister(7), 1:3, N)
        m3 = cvc(u, δ, w, KT_DATADIR, tmp; J = 10, strata = lev)
        for s in 1:3
            idx = findall(==(s), lev)
            ks = KaplanMeier(uc[idx], .!δ[idx]; TS = Float64, censored_first = true)
            @test (m3.ystar1[idx], m3.ystar2[idx]) == kt_leurgans(uc[idx], δ[idx], ks)
        end
    end
end
