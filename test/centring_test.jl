isdefined(@__MODULE__, :cf_shift_data) || include("centring_fixtures.jl")

# Tests A and B of v0.3.0. cvc() (model :tte) centres the times at their mean when the covariates span the constant and
# computes the trait side (censoring Kaplan–Meier curve, synthetic variables, D, tr(Y⋆V)) in Float64; the genotype side
# stays Float32 and receives Vy₁⋆ in place of y₁⋆. Both tests fail on v0.2.2 (commit cd8120a): it formed
# tr(Y⋆V) = Σ y₂⋆ - y₁⋆ᵀHHᵀy₁⋆ - tr(HHᵀD), a difference of sums of size N × (mean² + the variance W explains), in
# Float32 from the times as given. Test B's estimate checks also fail at each s on commit 3d43279, whose genotype
# side received y₁⋆ itself.

# Test A tolerances. The fits of ỹ and ỹ + c see centred times that differ only by Float64 rounding (about 1e-12 of
# their spread for |c| ≤ 1e4, 2e-10 for c = 1e6), which reaches the Float32 genotype side only by flipping the last bit
# (relative 2⁻²⁴ ≈ 6e-8) of a few Float32 inputs; with normal equations of condition number about 18, the estimates move
# by well under 1e-6 and the jackknife standard errors by under 1e-5 of their value (measured over 30 random shifts:
# 0 and 2.8e-7; at c = 1e6: 0 and 0, trace 1.2e-11). v0.2.2 misses these tolerances by 6e-4 (c = 100, strata) to 0.7
# (c = -8796 and 10000). The shift c = 1e6 makes the estimate check itself catch a fit that does not centre: such a fit
# moves h2 by 1.9e-5 (pooled) there (review F8a, a version with the centring switched off), while at the smaller shifts
# only the trace and the centred/shift checks catch it.
const CF_TOL_EST = 1e-5 # absolute, h2 and h2k
const CF_TOL_SE = 1e-4  # relative, h2se and h2kse

@testset "A. the estimates do not depend on a common shift of the times" begin
    d = cf_shift_data()
    tmp = mktempdir()
    n = length(d.u)
    for (curve, strata) in (("pooled curve", nothing), ("strata", d.strata))
        @testset "$curve" begin
            fits = map((0.0, -8796.0, 100.0, 10000.0, 1e6)) do c
                Random.seed!(1)
                m = cvc(d.u .+ c, d.δ, d.w, d.dir, tmp; J = 20, strata = strata)
                fit_me!(m)
                if hasfield(typeof(m), :shift) # v0.3.0: the times were centred at their mean
                    @test m.centred
                    @test m.shift == sum(d.u .+ c) / n
                    @test occursin("Times centred at their mean", sprint(show, m))
                end
                m
            end
            m0 = fits[1]
            @test 0.2 < m0.h2[] < 0.5
            for (c, m) in zip((-8796.0, 100.0, 10000.0, 1e6), fits[2:end])
                @test abs(m.h2[] - m0.h2[]) <= CF_TOL_EST
                @test maximum(abs, m.h2k .- m0.h2k) <= CF_TOL_EST
                @test abs(m.h2se[] / m0.h2se[] - 1) <= CF_TOL_SE
                @test maximum(abs, m.h2kse ./ m0.h2kse .- 1) <= CF_TOL_SE
                @test abs(m.h2_nn[] - m0.h2_nn[]) <= CF_TOL_EST
                @test m.trYstarV[1] ≈ m0.trYstarV[1] rtol = 1e-9
            end
        end
    end
end

# Test B tolerances. The synthetic variables, D and tr(Y⋆V) are Float64: against the BigFloat reference they agree to
# rounding (at s = 0.999 measured 3e-17, 3e-16, 2e-16 and 5e-16 relative; v0.2.2: 2.4e-7, 9.5e-7, 2.8e-6 and 1.4e-3).
# The estimates carry the rounding of the Float32 genotype side. Each genetic right-hand side r_k = tr(VKₖVY⋆) is formed
# there as yᵀKₖy - 2yᵀKₖHHᵀy + yᵀHHᵀKₖHHᵀy (+ D terms) with y the vector it receives. Since v0.3.0 (decision 96) that is
# Vy₁⋆, so HHᵀy ≈ 0 and r_k is a single quadratic form with a relative rounding error of order 10 × 2⁻²⁴ ≈ 6e-7, whatever
# the share s of y₁⋆ that W explains; the Gram matrix is good to about 5e-8 relative (condition number 11 here). With
# ∂h2/∂log r_k ≤ 0.7 in this fixture, |δh2| ≲ 2 × 0.7 × 6e-7 + 11 × 5e-8 ≈ 1.4e-6, and 5e-6 leaves a margin for other
# BLAS kernels (measured 1.5e-7 for h2 and 1.8e-7 for h2k at each s). With y = y₁⋆ instead (commit 3d43279, before
# decision 96) the three terms are about ρ = 1/(1 - s) times larger than r_k, and the error grows with ρ: 1.6e-5,
# 1.5e-4 and 1.6e-3 at s = 0.99, 0.999 and 0.9999 (v0.2.2 at s = 0.999: 3.3e-3).
const CF_TOL_SYN = 1e-12 # absolute, synthetic variables and D (centred scale, values of order 0.2)
const CF_TOL_TR = 1e-10  # relative, tr(Y⋆V)
const CF_TOL_REF = 5e-6  # absolute, h2 and h2k against the reference

@testset "B. covariates that explain a share s of the centred y₁⋆: against the reference by the definition" begin
    tmp = mktempdir()
    setprecision(BigFloat, 128) do
        Vb = nothing
        for s in (0.99, 0.999, 0.9999)
            @testset "s = $s" begin
                d = cf_explained_data(s)
                n = length(d.u)
                y1, y2 = cf_ref_synthetic(d.u, d.δ, d.strata)
                Vb === nothing && (Vb = cf_ref_V(d.w)) # the same covariates at every s
                vy = Vb * y1
                # the fixture: W explains a share s of the sum of squares of the centred y₁⋆; mean² + the W part is
                # more than 4e5 times the residual sum of squares
                @test abs(1 - sum(abs2, vy) / sum(abs2, y1 .- sum(y1) / n) - s) < 1e-6
                @test (sum(abs2, y1) - sum(abs2, vy)) / sum(abs2, vy) > 4e5
                Random.seed!(1)
                m = cvc(d.u, d.δ, d.w, d.dir, tmp; J = 10, strata = d.strata)
                c = BigFloat(cf_shift(m))
                @test !hasfield(typeof(m), :shift) || (m.centred && m.shift == sum(d.u) / n)
                # synthetic variables and D: those of ỹ .- c (y₁⋆ - c and y₂⋆ - 2c y₁⋆ + c²)
                @test maximum(abs, BigFloat.(m.ystar1) .- (y1 .- c)) <= CF_TOL_SYN
                @test maximum(abs, BigFloat.(m.ystar2) .- (y2 .- 2c .* y1 .+ c^2)) <= CF_TOL_SYN
                @test maximum(abs, (BigFloat.(m.ystar2) .- BigFloat.(m.ystar1) .^ 2) .- (y2 .- y1 .^ 2)) <= CF_TOL_SYN
                fit_me!(m)
                @test abs(m.trYstarV[1] / cf_ref_trYstarV(Vb, y1, y2) - 1) <= CF_TOL_TR
                ref = cf_ref_estimates(Vb, y1, y2, d.X, d.M, m.randZ)
                @test abs(m.h2[] - ref.h2) <= CF_TOL_REF
                @test maximum(abs, m.h2k .- ref.h2k) <= CF_TOL_REF
            end
        end
    end
end
