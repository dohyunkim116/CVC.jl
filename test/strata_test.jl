using CVC, Test, DelimitedFiles, Random

# Tests of the `strata` keyword on the example data in data/ (N = 5,000, K = 10, C = 10, 20% censored).
const STRATA_DATADIR = normpath(joinpath(@__DIR__, "..", "data"))

@testset "strata keyword" begin
    u = vec(readdlm(joinpath(STRATA_DATADIR, "u.txt")))
    δ = Bool.(vec(readdlm(joinpath(STRATA_DATADIR, "delta.txt"))))
    w = readdlm(joinpath(STRATA_DATADIR, "w.txt"))
    N = length(u)
    tmp = mktempdir()

    Random.seed!(1)
    m0 = cvc(u, δ, w, STRATA_DATADIR, tmp)

    @testset "a single stratum equals the marginal fit" begin
        Random.seed!(1)
        m1 = cvc(u, δ, w, STRATA_DATADIR, tmp; strata = fill(1, N))
        @test m0.strata === nothing
        @test m1.strata == fill(1, N)
        @test m1.ystar1 == m0.ystar1
        @test m1.ystar2 == m0.ystar2
        @test m1.randZ == m0.randZ
        fit_me!(m0)
        fit_me!(m1)
        @test m1.h2 == m0.h2
        @test m1.h2se == m0.h2se
        @test m1.h2k == m0.h2k
        @test m1.h2kse == m0.h2kse
        @test occursin("marginal Kaplan–Meier", sprint(show, m0))
        @test occursin("Kaplan–Meier within 1 strata", sprint(show, m1))
    end

    @testset "each stratum uses its own Kaplan–Meier curve" begin
        lev = rand(MersenneTwister(7), 1:3, N)
        labels = ["a", "b", "c"][lev]               # non-integer labels go through indexin(strata, unique(strata))
        Random.seed!(1)
        m = cvc(u, δ, w, STRATA_DATADIR, tmp; strata = labels)
        @test sort(unique(m.strata)) == [1, 2, 3]
        @test m.randZ == m0.randZ                   # the stratified path draws no extra random numbers
        for s in 1:3
            idx = findall(==(s), lev)
            # copies, not views; the times centred as cvc() centres them, and the curve in Float64 (v0.3.0)
            us, ds = u[idx] .- m.shift, δ[idx]
            kmc = KaplanMeier(us, .!ds; TS = Float64, censored_first = true)
            y1 = Vector{Float64}(undef, length(idx))
            y2 = similar(y1)
            CVC.synthetic!(y1, y2, us, ds, kmc, CVC.intgrl(kmc), CVC.intgrl2(kmc))
            @test m.ystar1[idx] == y1
            @test m.ystar2[idx] == y2
        end
        @test m.ystar1 != m0.ystar1                 # the strata change the synthetic variables
    end

    @testset "a stratum without censored members keeps the observed values" begin
        labels = ifelse.(δ, "event", "censored")
        m = cvc(u, δ, w, STRATA_DATADIR, tmp; strata = labels)
        @test m.centred
        @test m.ystar1[δ] == u[δ] .- m.shift          # the centred times (v0.3.0), in Float64
        @test m.ystar2[δ] == (u[δ] .- m.shift) .^ 2
        @test all(isfinite, m.ystar1) && all(isfinite, m.ystar2)
    end

    @testset "argument checks" begin
        @test_throws ArgumentError cvc(u, δ, w, STRATA_DATADIR, tmp; strata = fill(1, N - 1))
        @test_throws ArgumentError cvc(u, δ, w, STRATA_DATADIR, tmp; strata = [missing; fill(1, N - 1)])
    end
end
