module CVC

using Distributions, LinearAlgebra, Printf, Reexport, Roots, SnpArrays, Random, StatsBase
using NonNegLeastSquares
using CodecZlib, CodecXz, CodecBzip2, CodecZstd, TranscodingStreams, Mmap
using DelimitedFiles: readdlm, writedlm
using DataFrames
import Base: length, Slice, OneTo, UnitRange
import LinearAlgebra: BlasReal, copytri!
import Statistics: mean, var
@reexport using StatsModels

include("km.jl")
include("snparray_tools.jl")
include("codec.jl")
include("synvar.jl")

export 
    # types
    cvc,
    working_array,
    KaplanMeier,
    # functions
    fit_me!,
    length,
    mean,
    nobs,
    Survival,
    var,
    standardize!,
    generate_design_matrices,
    generate_design_matrices_with_missing,
    generate_MAFs,
    compute_mean_component,
    parse_datapath,
    get_N,
    get_Mₖ,
    make_complete_data,
    coef,
    coefnames,
    show_sim_res,
    show_sim_res2,
    fit_res,
    save_sim_res,
    paramnames,
    params

function compute_M!(M::Matrix, M_k::Vector, K, J)
    for k in 1:K
        # All blocks except the last get the same size
        base_size = M_k[k] ÷ J
        
        # First J-1 blocks all get exactly base_size
        for j in 1:(J-1)
            M[k,j] = base_size
        end
        
        # Last block gets all remaining SNPs
        M[k,J] = M_k[k] - base_size * (J-1)
    end
end

"""
    exclude_zero_variance_snps!(M_k, sa_array)

Find the SNPs of each partition whose genotypes have zero variance in the sample (see
`zero_variance_snps`) and leave them out of the fit. Their standardized columns are all
zero, so counting them in `M_k` would make tr(Kₖ) = tr(XₖXₖᵀ) / M_k fall below the n that the
identity column of the normal equations assumes (`update_b!`), biasing every φₖ and h²
estimate. `M_k` is reduced in place to the SNPs with nonzero variance; the jackknife
blocks, every `M̃[k, j]` and the reported SNP counts then refer to those SNPs only.
Returns `snpcols` (for each partition, the columns of `sa_array[k]` that enter the fit)
and `M0_k` (the number of SNPs excluded from each partition).
"""
function exclude_zero_variance_snps!(M_k::Vector{Int}, sa_array::Vector{SnpArray})
    K = length(sa_array)
    snpcols = Vector{Vector{Int}}(undef, K)
    M0_k = zeros(Int, K)
    for k in 1:K
        size(sa_array[k], 2) == M_k[k] || throw(DimensionMismatch(
            "G$k.bed holds $(size(sa_array[k], 2)) SNPs but G$k.bim lists $(M_k[k])"))
        zv = zero_variance_snps(sa_array[k])
        snpcols[k] = setdiff(1:M_k[k], zv)
        M0_k[k] = length(zv)
        M0_k[k] == 0 && continue
        @info "CVC: partition $k: $(M0_k[k]) of $(M_k[k]) SNPs have zero variance in the sample; excluded (M_k now $(M_k[k] - M0_k[k]))"
        M_k[k] >= M0_k[k] + 2 || throw(ArgumentError(
            "partition $k: $(M_k[k] - M0_k[k]) of its $(M_k[k]) SNPs have nonzero variance in the sample; " *
            "each component needs at least 2 (remove the partition or merge it with another)"))
        M_k[k] -= M0_k[k]
    end
    snpcols, M0_k
end

function construct_sa_array!(sa_array::Array{SnpArray,1}, genopath::AbstractString, n::Int, K::Int)
    for k in 1:K
        Gpath = isfile("$(genopath)/G$k.bed.gz") ? "$(genopath)/G$k.bed.gz" : "$(genopath)/G$k.bed"
        sa_array[k] = SnpArray(Gpath, n)
    end
end

function filter_sa_array!(
    sa_array::Array{SnpArray,1},
    rowinds::AbstractVector{<:Integer}
    )
    n = size(sa_array[1], 1)
    if eltype(rowinds) == Bool
        @assert length(rowinds) == n "Length of rowinds should be same as number of individuals"
        rmask = rowinds
    else
        rmask = falses(n)
        rmask[rowinds] .= true
    end
    for k in eachindex(sa_array)
        Gₖ = SnpArray(undef, count(rmask), size(sa_array[k], 2))
        Gₖ .= @view sa_array[k][rmask, :]
        sa_array[k] = Gₖ
    end
end

function construct_sla_array!(sla_array::Array{SnpLinAlg{T}, 1}, sa_array::Array{SnpArray,1}, K::Int) where T
    for k in 1:K
        Xₖ = SnpLinAlg{T}(sa_array[k], model = ADDITIVE_MODEL, center = true, scale = true)
        standardize!(Xₖ, sa_array[k])
        sla_array[k] = Xₖ
    end
end

function construct_sla_array!(sla_array::Array{SnpLinAlg{T}, 1}, genopath, n::Int, K::Int) where T
    for k in 1:K
        Gpath = isfile("$(genopath)/G$k.bed.gz") ? "$(genopath)/G$k.bed.gz" : "$(genopath)/G$k.bed"
        Gₖ = SnpArray(Gpath, n)
        Xₖ = SnpLinAlg{T}(Gₖ, model = ADDITIVE_MODEL, center = true, scale = true)
        standardize!(Xₖ,Gₖ)
        sla_array[k] = Xₖ
    end
end

function construct_randZ̃!(
    randZ̃::Matrix{T}, 
    H::Union{Matrix{T}, 
            SubArray{T, 2, Matrix{T}, Tuple{Slice{OneTo{Int64}}, UnitRange{Int64}}, true},
            Transpose{T, Matrix{T}},
            Transpose{T, SubArray{T, 2, Matrix{T}, Tuple{Slice{OneTo{Int64}}, UnitRange{Int64}}, true}}
            },
    randZ::Matrix{T}
    ) where T    
    HtZ = Matrix{T}(undef, size(H, 2), size(randZ, 2))
    mul!(HtZ, transpose(H), randZ)
    mul!(randZ̃, H, HtZ)
end

function construct_randZ̃̃!(
    randZ̃̃::Matrix{T}, 
    H̃::Union{Matrix{T}, 
            SubArray{T, 2, Matrix{T}, Tuple{Slice{OneTo{Int64}}, UnitRange{Int64}}, true},
            Transpose{T, Matrix{T}},
            Transpose{T, SubArray{T, 2, Matrix{T}, Tuple{Slice{OneTo{Int64}}, UnitRange{Int64}}, true}}
            },
    H::Union{Matrix{T}, 
            Transpose{T, Matrix{T}},
            SubArray{T, 2, Matrix{T}, Tuple{Slice{OneTo{Int64}}, UnitRange{Int64}}, true},
            Transpose{T, SubArray{T, 2, Matrix{T}, Tuple{Slice{OneTo{Int64}}, UnitRange{Int64}}, true}}
            },
    randZ::Matrix{T}
    ) where T
    H̃tZ = Matrix{T}(undef, size(H̃, 2), size(randZ, 2))
    mul!(H̃tZ, transpose(H̃), randZ)
    mul!(randZ̃̃, H, H̃tZ)
end

# HHtystar1 is used in computing trYstarV, V_kj and trKₖPYstar
function update_HHtystar!(
    HHtystar1::Vector{T},
    H::Union{Matrix{T}, 
            SubArray{T, 2, Matrix{T}, Tuple{Slice{OneTo{Int64}}, UnitRange{Int64}}, true},
            Transpose{T, Matrix{T}},
            Transpose{T, SubArray{T, 2, Matrix{T}, Tuple{Slice{OneTo{Int64}}, UnitRange{Int64}}, true}}
            },
    ystar1::Vector{T}
    ) where T
    Htystar1 = Vector{T}(undef, size(H, 2))
    mul!(Htystar1, transpose(H), ystar1)    
    mul!(HHtystar1, H, Htystar1)
end

# The constant vector counts as lying in the span of the covariates when the residual of its projection is at most
# this fraction of its norm √N. Covariates that contain it (an intercept, or indicators that sum to one) leave a residual
# of rounding size, about 1e-15 to 1e-13; covariates without it leave much more (a calendar year 2010 ± 1 alone: 5e-4).
const CONSTANT_IN_SPAN_RTOL = 1e-8

"""
    constant_in_span(H, N)

Whether the constant N-vector lies in the column space of `H`, an orthonormal Float64 basis of the covariates (`nothing`
when there are none): ‖1 − HHᵀ1‖ ≤ `CONSTANT_IN_SPAN_RTOL` × √N. Returns the decision and the relative residual
‖1 − HHᵀ1‖ / √N.
"""
function constant_in_span(H::Union{Nothing, AbstractMatrix{Float64}}, N::Int)
    (H === nothing || size(H, 2) == 0) && return false, 1.0
    rel = norm(ones(N) .- H * vec(sum(H; dims = 1))) / sqrt(N)
    rel <= CONSTANT_IN_SPAN_RTOL, rel
end

"""
    has_constant_column(w)

Whether the covariate matrix `w` has an explicit intercept: a column whose entries are all equal and nonzero.
"""
has_constant_column(w::AbstractMatrix) = any(col -> !isempty(col) && !iszero(col[1]) && all(==(col[1]), col), eachcol(w))
has_constant_column(w) = false

"""
    check_centring(ỹ, ỹc, c)

Throw an `ArgumentError` unless the centred times `ỹc` (`ỹ .- c` in Float64) have exactly the order and the ties of
the times `ỹ`, on which the censoring Kaplan–Meier curve depends. Subtracting a constant in Float64 is monotone, so the
only possible change is that two distinct times become equal. The message names the two observations (their indices)
and c, but no individual time.
"""
function check_centring(ỹ::AbstractVector, ỹc::AbstractVector{Float64}, c::Float64)
    p = sortperm(ỹ)
    for i in 1:length(p) - 1
        a, b = p[i], p[i + 1]
        (ỹ[a] == ỹ[b] ? ỹc[a] == ỹc[b] : ỹc[a] < ỹc[b]) && continue
        throw(ArgumentError("cvc: subtracting the mean of the times, c = $c, would not keep their order and ties: " *
            "observations $a and $b have distinct times that would become equal. The censoring Kaplan–Meier curve " *
            "depends on the order and the ties of the times, so cvc() does not centre them. Times this close differ " *
            "only by rounding: round them (for example to 1e-9) before calling cvc()"))
    end
    nothing
end

"""
    centre_times(ỹ, H, intercept)

Model `:tte`: the checks of the times, which `cvc()` runs before it reads any genotype file, since they can refuse.
Throws an `ArgumentError` if a time is not finite. The times are centred when `w` has an explicit intercept
(`intercept`, from `has_constant_column`) or the constant vector lies in the span of `H`, the orthonormal Float64 basis
of the covariates (`nothing` when there are none; `constant_in_span`): c = the mean of all of them (events and censored
alike) is subtracted, after `check_centring`; otherwise c = 0. The first test catches an intercept that the second
misses when `w` is so badly conditioned that its rank is truncated. Returns `(centred, shift, ỹc)`, with `ỹc` the
times in Float64, centred or not.
"""
function centre_times(ỹ::AbstractVector, H::Union{Nothing, AbstractMatrix{Float64}}, intercept::Bool)
    N = length(ỹ)
    i = findfirst(t -> !isfinite(t), ỹ)
    i === nothing || throw(ArgumentError("cvc: time $i is not finite; every time must be finite"))
    y = convert(Vector{Float64}, ỹ)
    centred = intercept || first(constant_in_span(H, N))
    shift = centred ? sum(y) / N : 0.0
    ỹc = centred ? y .- shift : y
    centred && check_centring(ỹ, ỹc, shift)
    (centred = centred, shift = shift, ỹc = ỹc)
end

"""
    trait_side_tte(ỹc, δ, codes, H, ncolH, T)

The trait side of model `:tte`, in Float64 (v0.3.0), from the times `ỹc` as `centre_times` returned them (centred or
not). `H` is the orthonormal Float64 basis of the covariates (`nothing` when `w` is zero) and `ncolH` the number of
columns of its copy in `T`. From the times `ỹc`, all in Float64: the censoring Kaplan–Meier
curve (`censored_first = true`) and its integrals, the Leurgans synthetic variables y₁⋆ and y₂⋆ (within strata when
`codes` is given), D = diag(y₂⋆ − y₁⋆²), the residual Vy₁⋆ = y₁⋆ − HHᵀy₁⋆ and HHᵀVy₁⋆ (zero up to rounding), and
tr(Y⋆V) = ‖Vy₁⋆‖² + Σᵢ dᵢ (1 − (HHᵀ)ᵢᵢ) = Σᵢ y₂⋆ᵢ − y₁⋆ᵀHHᵀy₁⋆ − tr(HHᵀD), with Y⋆ = y₁⋆y₁⋆ᵀ + D and V = I − HHᵀ.
Returns them in a named tuple, with the copies in `T` of D, HHᵀVy₁⋆ and DH that the genotype side receives (it
receives Vy₁⋆ in place of y₁⋆; see the docstring of `cvc`).
"""
function trait_side_tte(
    ỹc     :: Vector{Float64},
    δ      :: Union{Vector{Bool}, BitVector},
    codes  :: Union{Nothing, Vector{Int}},
    H      :: Union{Nothing, AbstractMatrix{Float64}},
    ncolH  :: Int,
    ::Type{T}
    ) where T
    N = length(ỹc)
    kmc = KaplanMeier(ỹc, .!δ; TS = Float64, censored_first = true)
    cec, cec2 = intgrl(kmc), intgrl2(kmc)
    ystar1, ystar2 = Vector{Float64}(undef, N), Vector{Float64}(undef, N)
    if codes === nothing
        synthetic!(ystar1, ystar2, ỹc, δ, kmc, cec, cec2)
    else
        synthetic_stratified!(ystar1, ystar2, ỹc, δ, codes; TS = Float64)
    end
    d = ystar2 .- ystar1 .^ 2
    H̃ = zeros(T, N, ncolH)
    if H === nothing
        Vystar1, HHtVystar1, lev = copy(ystar1), zeros(N), zeros(N)
    else
        Vystar1 = ystar1 .- H * (H' * ystar1)
        HHtVystar1 = H * (H' * Vystar1)
        lev = vec(sum(abs2, H; dims = 2)) # diagonal of HHᵀ
        H̃ .= d .* H
    end
    trYstarV = sum(abs2, Vystar1) + sum(d) - dot(d, lev)
    (kmc = kmc, cec = cec, cec2 = cec2, ystar1 = ystar1, ystar2 = ystar2,
     trYstarV = trYstarV, Vystar1 = Vystar1, d = convert(Vector{T}, d), HHtystar1 = convert(Vector{T}, HHtVystar1),
     H̃ = H̃)
end

struct cvc{TT <: Real, T <: Real}
    # data
    ỹ           :: Vector{TT}    # observed event times: zᵢ = yᵢ ∧ cᵢ
    δ           :: Vector{Bool}  # censoring status: δᵢ = 1{yᵢ ≤ cᵢ}
    cr          :: Real
    model       :: Symbol
    datapath    :: String # data path containing plink1 genotype file set, and covaraite matrix file
    temp_dir    :: String # temporary directory for storing memory-mapped files
    N           :: Int
    Mtotal      :: Int
    C           :: Int
    K           :: Int
    J           :: Int
    B           :: Int
    M           :: Matrix{Int}
    M̃           :: Matrix{Int}
    M_k         :: Vector{Int}   # SNPs of each partition in the fit: those with nonzero variance in the sample
    M0_k        :: Vector{Int}   # SNPs of each partition excluded for zero variance in the sample
    snpcols     :: Vector{Vector{Int}} # columns of sa_array[k] in the fit (blocks of the jackknife are taken from these)
    maf_mat_jack:: Matrix{T}
    # parameters
    isfitted    :: Vector{Bool}
    sums_dirty  :: Vector{Bool}    # true once fit_me! has started adding to the sums of the genotype side; only cvc() makes it false (a later call zeroes them first)
    ϕg          :: Vector{TT}
    ϕe          :: Vector{TT}
    ϕ           :: Vector{TT}
    ϕse         :: Vector{TT}
    h2          :: Vector{TT}
    h2se        :: Vector{TT}
    h2k         :: Vector{TT}
    h2kse       :: Vector{TT}
    Jack        :: Matrix{T} # matrix containing jackknife estimates of ϕg and ϕe
    ϕg_nn       :: Vector{TT}
    ϕe_nn       :: Vector{TT}
    ϕ_nn        :: Vector{TT}
    ϕse_nn      :: Vector{TT}
    h2_nn       :: Vector{TT}
    h2se_nn     :: Vector{TT}
    h2k_nn      :: Vector{TT}
    h2kse_nn    :: Vector{TT}
    Jack_nn        :: Matrix{T}
    # synthetic variables (model :tte: of the times ỹ .- shift, computed in Float64, stored in the element type of ỹ)
    ystar1      :: Vector{TT}      # first moment synthetic variable E(y⋆)=E(y)
    ystar2      :: Vector{TT}      # second moment synthetic variable E(y⋆²)=E(y²)
    ystar1_geno :: Vector{TT}      # what the genotype side uses for y₁⋆: model :tte, Vy₁⋆ = y₁⋆ - HHᵀy₁⋆ (Float64-computed); other models, ystar1 itself (the same array)
    ystar_built :: Tuple{Vector{TT}, Vector{TT}} # model :tte: copies of ystar1 and ystar2 as cvc() computed them (fit_me! refuses if they changed); other models: empty
    # KM objects
    km          :: KaplanMeier{TT, T} # Kaplan-Meier estiamte of phenotype distn (of ỹ as given)
    kmc         :: KaplanMeier     # Kaplan-Meier estimate of censoring distn (censored_first = true); model :tte: of ỹ .- shift, times and survival in Float64 (also when ỹ is Float32)
    cec         :: Vector{TT}      # compensation term ∫ᵗʲ G(t) / (1 - G(t)) dt in first moment Leurgan's method
    cec2        :: Vector{TT}      # compensation term ∫ᵗʲ 2tG(t) / (1 - G(t)) dt in second moment Leurgan's method
    strata      :: Union{Nothing, Vector{Int}} # stratum codes when the censoring distribution is estimated within strata
    # centring of the times (model :tte; see the docstring of cvc)
    centred     :: Bool            # true: the mean of ỹ was subtracted before the censoring curve and the synthetic variables
    shift       :: Float64         # the constant subtracted from ỹ (0.0 when not centred)
    # fixed effect related variables (these are not used in the current version of the code)
    ŷ           :: Vector{TT}
    w           :: Matrix{TT}
    # for solving normal equations
    trYstarV    :: Vector{Float64} # tr(Y⋆V); model :tte: computed in Float64 by cvc(), otherwise in T by fit_me!
    # working arrays
    H           :: Matrix{T}
    HHtystar1   :: Vector{T}       # HHᵀ ystar1_geno: model :tte, HHᵀVy₁⋆ (zero up to rounding, Float64-computed); other models, HHᵀy₁⋆
    H̃           :: Matrix{T}
    d           :: Vector{T}
    randZ       :: Matrix{T}
    randZ̃       :: Matrix{T}
    #randZ̃̃       :: Matrix{T}
    L̃_0        :: Vector{T}
    L̃        :: Matrix{T}
    R̃_0        :: Vector{T}
    R̃        :: Matrix{T}
    S̃_0        :: Vector{T}
    S̃        :: Matrix{T}
    F̃_0        :: Vector{T}
    F̃        :: Matrix{T}
    Ṽ_0        :: Vector{T}
    Ṽ        :: Matrix{T}
    Q̃_0        :: Matrix{T}
    Q̃_kj_array  :: Array{AbstractArray{T},1}
    U_0        :: Array{T,3}
    Ũ_0        :: Array{T,3}
    HHtU_0     :: Array{T,3}
    U_kj_array :: Array{AbstractArray{T},1}
    Ũ_kj_array :: Array{AbstractArray{T},1}
    HtU_jl       :: Matrix{T}
    HHtU_jl     :: Matrix{T}
    ŨZ̃̃          :: Array{T,3}
    trPKₖPYstar_array :: Array{T, 3}
    sa_array   :: Array{SnpArray, 1}
    sla_array   :: Array{SnpLinAlg, 1}
end

"""
    cvc(ỹ, δ, w, datapath, tempdir_parent; model = :tte, J = 100, B = 10, strata = nothing)

Set up the censored variance component model of the times `ỹ` (for example log ages at onset or censoring) with
event indicators `δ` (`true` = event observed: T ≤ C), the N × C covariate matrix `w` (include an intercept column),
the partitioned PLINK genotypes `G1.bed`, ..., `GK.bed` in `datapath`, and working files in a new directory under
`tempdir_parent`; fit it with [`fit_me!`](@ref).

# Keyword arguments
- `model`: `:tte` (time to event with right censoring; the default). For any other value the trait side is computed
  as in v0.2.2: in Float32, from the times as given, without centring.
- `J`: number of jackknife blocks (lowered when a partition has fewer SNPs with nonzero variance).
- `B`: number of random probe vectors of the trace estimator.
- `strata`: stratum labels, one per observation: the censoring distribution is then estimated by Kaplan–Meier within
  each level instead of once for the whole sample.

# Centring and precision of the trait side (v0.3.0, model `:tte`)
The fit sees the trait only through V Y⋆ V, with Y⋆ = y₁⋆y₁⋆ᵀ + D, D = diag(y₂⋆ − y₁⋆²) and V = I − W(WᵀW)⁻¹Wᵀ. When the
covariates span the constant vector, subtracting a constant c from every time leaves V Y⋆ V unchanged: the censoring
Kaplan–Meier curve depends only on the order and the ties of the times, y₁⋆ becomes y₁⋆ − c, y₂⋆ becomes
y₂⋆ − 2c y₁⋆ + c² (so D is unchanged), and V1 = 0. In floating point, however, the total-variance term
tr(Y⋆V) = Σ y₂⋆ − y₁⋆ᵀHHᵀy₁⋆ − tr(HHᵀD) (H an orthonormal basis of W) is a difference of sums of size
N × (mean² + the variance that W explains), and in Float32 it lost most of its digits for times with a large mean.
`cvc()` therefore

1. centres the times when `w` has a column whose entries are all equal and nonzero (an explicit intercept) or the
   constant vector lies in the span of `w` (tested with the Float64 basis: residual of its projection at most
   1e-8 √N; the first test catches an intercept that the second misses when `w` is so badly conditioned that its
   rank is truncated): it subtracts c = the mean of all the times, events and censored alike, before the censoring
   curve and the synthetic variables are computed. Subtracting c in Float64 cannot reorder the times but could merge
   two distinct ones; `cvc()` checks that the centred times have exactly the order and the ties of `ỹ` and throws an
   `ArgumentError` otherwise. These checks of the times run before any genotype file is read. When neither holds (no
   intercept, or `w` all zero), the times are not centred: the mean is then legitimately part of the total variance.
   `m.centred` and `m.shift` (c, or 0.0) record what was done, and `show` prints it;
2. computes the trait side in Float64: the censoring Kaplan–Meier curve, y₁⋆, y₂⋆, D, tr(Y⋆V) and the residual
   Vy₁⋆ = y₁⋆ − HHᵀy₁⋆, all covariate terms with the Float64 basis of `w`. Everything that involves the genotypes or
   the random probes stays Float32 (as `H`). It uses Vy₁⋆ in place of y₁⋆ (`m.ystar1_geno`, in the element type of
   `ỹ`), and receives copies in Float32 of D, DH and HHᵀVy₁⋆ (zero up to rounding). This is exact: the genotype side
   forms each genetic right-hand side as yᵀKₖy − 2yᵀKₖHHᵀy + yᵀHHᵀKₖHHᵀy (+ D terms) = (Vy)ᵀKₖ(Vy) + tr(VKₖVD),
   which is the same for y = y₁⋆ and y = Vy₁⋆ because V is a projection. With y = Vy₁⋆ the part of y₁⋆ that W
   explains never enters a Float32 sum, and the three terms no longer cancel.

The estimates (`h2`, `h2k`, `ϕ`, their standard errors, and what `fit_me!` returns) do not depend on c except through
rounding. `m.ỹ` and `m.km` are the times as given; `m.kmc` (its `times`), `m.cec`, `m.cec2`, `m.ystar1` and `m.ystar2`
are on the centred scale `ỹ .- m.shift` (the synthetic variables of `ỹ` itself are `m.ystar1 .+ m.shift` and
`m.ystar2 .+ 2m.shift .* m.ystar1 .+ m.shift^2`). `m.ystar1_geno` is Vy₁⋆, and `m.HHtystar1` is HHᵀVy₁⋆ (both do not
depend on c). `m.ystar1`, `m.ystar2`, `m.ystar1_geno`, `m.cec` and `m.cec2` are stored in the element type of `ỹ`,
`m.kmc` with Float64 times and survival (Float64 times also when `ỹ` is Float32), and `m.trYstarV` (Float64) is set by `cvc()` rather than by `fit_me!`. `m.ystar_built`
holds copies of `m.ystar1` and `m.ystar2`: `fit_me!` refuses to fit if they were changed, since tr(Y⋆V) and Vy₁⋆ were
computed from them. Times must be finite. For other values of `model`, `m.ystar1_geno` is `m.ystar1` itself (the same
array) and `m.ystar_built` is empty.
"""
function cvc(
    ỹ            :: AbstractVector{TT},
    δ            :: Union{Vector{Bool}, BitVector},
    w            :: AbstractArray,
    datapath     :: String,
    tempdir_parent     :: AbstractString;
    model = :tte,
    J = 100,     # Allow customizing initial number of jackknife blocks
    B = 10,      # Allow customizing number of random vectors
    strata::Union{Nothing, AbstractVector} = nothing # stratum labels: censoring distribution estimated within each level
    ) where {TT}
    @assert length(ỹ) == length(δ) "Lengths of ỹ and δ should be same"
    if strata === nothing
        codes = nothing
    else
        length(strata) == length(ỹ) || throw(ArgumentError(
            "strata has length $(length(strata)); it must have one label per observation ($(length(ỹ)))"))
        any(ismissing, strata) && throw(ArgumentError("strata contains missing labels"))
        codes = Vector{Int}(indexin(strata, unique(strata)))
    end
    # the covariates: an orthonormal Float64 basis H of their column space (none when w is zero), reporting a rank below
    # the number of columns. Before any genotype file is read, since model :tte needs H to decide on the centring
    if !iszero(w)
        w = convert(Matrix{Float64}, w)
        F        = svd(w)
        r         = rank(Diagonal(F.S))
        r < size(w, 2) && @info "cvc: w has $(size(w, 2)) columns but numerical rank $r; the fit uses the $r directions " *
            "with the largest singular values and drops $(size(w, 2) - r)"
        H         = @view(F.U[:, 1:r])
    else
        H = w
    end
    # model :tte: the checks of the times (finite; centring and its check), which can refuse, before any genotype file
    # is read
    times = model == :tte ? centre_times(ỹ, iszero(w) ? nothing : H, has_constant_column(w)) : nothing
    T        = Float32
    N        = get_N(datapath)
    K        = filter(contains(r"G\d+.bed"), readdir(datapath)) |> length
    sa_array = Array{SnpArray,1}(undef, K)
    construct_sa_array!(sa_array, datapath, N, K)
    censored = true
    cr = round((N - count(δ)) / N, digits = 4)
    sla_array = Array{SnpLinAlg{T}, 1}(undef, K);
    construct_sla_array!(sla_array, sa_array, K)
    M_k      = Vector{Int}(undef, K)
    M_k     .= get_Mₖ.(1:K, datapath)
    snpcols, M0_k = exclude_zero_variance_snps!(M_k, sa_array)
    Mtotal = sum(M_k)
    C = size(w, 2)
    # Dynamically adjust J if any component has fewer SNPs than J
    min_M_k = minimum(M_k)
    @assert min_M_k >= 2 "Each component must have at least 2 SNPs"
    if min_M_k <= J
        J_old = J
        J = max(2, min_M_k)  # Ensure J doesn't go below 2
        @info "Reducing jackknife blocks from $J_old to $J because smallest component has only $min_M_k SNPs"
    end
    
    M        = Matrix{Int}(undef, K, J)
    compute_M!(M, M_k, K, J)
    M̃        = similar(M)
    M̃       .= M_k .- M
    # cannot fire: 2 <= J <= minimum(M_k) gives M̃[k, j] >= 1; kept as a guard
    minimum(M̃) >= 1 || throw(ArgumentError("a jackknife leave-one-block-out set has no SNP with nonzero variance"))
    maf_mat_jack = Matrix{T}(undef, K, J + 1)
    ŷ        = Vector{TT}(undef, N)
    # model :tte: the trait side in Float64, from the times as centre_times left them and the Float64 basis H of the
    # covariates (none when w is zero); computed here, while H is still Float64
    tte = model == :tte ? trait_side_tte(times.ỹc, δ, codes, iszero(w) ? nothing : H, size(H, 2), T) : nothing
    H         = convert(Matrix{T}, H)
    temp_dir_path = mktempdir(tempdir_parent, cleanup = false)
    isfitted  = [false]
    sums_dirty = [false] # cvc() leaves every sum of the genotype side at zero
    ϕg        = Vector{T}(undef, K)
    ϕe        = Vector{T}(undef, 1)
    ϕ         = Vector{T}(undef, K + 1)
    ϕse       = Vector{T}(undef, K + 1)
    h2        = Vector{T}(undef, 1)
    h2se      = Vector{T}(undef, 1)
    h2k       = Vector{T}(undef, K + 1)
    h2kse     = Vector{T}(undef, K + 1)
    Jack      = Matrix{T}(undef, K + 1, J + 1)
    ϕg_nn     = Vector{T}(undef, K)
    ϕe_nn     = Vector{T}(undef, 1)
    ϕ_nn      = Vector{T}(undef, K + 1)
    ϕse_nn    = Vector{T}(undef, K + 1)
    h2_nn     = Vector{T}(undef, 1)
    h2se_nn   = Vector{T}(undef, 1)
    h2k_nn       = Vector{T}(undef, K + 1)
    h2kse_nn     = Vector{T}(undef, K + 1)
    Jack_nn   = Matrix{T}(undef, K + 1, J + 1)
    km        = KaplanMeier(ỹ, δ, TS = T)
    trYstarV  = Vector{Float64}(undef, 1)
    if tte === nothing # a model other than :tte: the trait side of v0.2.2, unchanged
        ystar1    = Vector{T}(undef, N)
        ystar2    = Vector{T}(undef, N)
        # δ = 1{T ≤ C}: an event at t is not at risk of an observed censoring at t, so it leaves the risk set of the
        # censoring curve first (censored_first; the default convention biases the curve up after tied times)
        kmc       = KaplanMeier(ỹ, .!δ, TS = T, censored_first = true)
        cec = intgrl(kmc)
        cec2 = intgrl2(kmc)
        HHtystar1 = Vector{T}(undef, N)
        H̃         = similar(H)
        d         = Vector{T}(undef, N)
        centred, shift = false, 0.0
    else
        kmc, cec, cec2 = tte.kmc, tte.cec, tte.cec2
        # y₁⋆, y₂⋆ and Vy₁⋆ in the element type of ỹ; the genotype side uses Vy₁⋆ in place of y₁⋆ (exact: the fit sees
        # y₁⋆ only through Vy₁⋆), so the part of y₁⋆ that W explains never enters its sums
        ystar1, ystar2 = convert(Vector{TT}, tte.ystar1), convert(Vector{TT}, tte.ystar2)
        ystar1_geno = convert(Vector{TT}, tte.Vystar1)
        ystar_built = (copy(ystar1), copy(ystar2)) # what tr(Y⋆V) and Vy₁⋆ were computed from (fit_me! checks them)
        centred, shift = times.centred, times.shift
        trYstarV[1] = tte.trYstarV
        HHtystar1, H̃, d = tte.HHtystar1, tte.H̃, tte.d # Float32 copies for the genotype side
    end
    randZ    = Matrix{T}(undef, N, B)
    randZ̃    = Matrix{T}(undef, N, B)
    L̃_0     = zeros(T, K)
    L̃     = zeros(T, K, J)
    R̃_0     = zeros(T, K)
    R̃     = zeros(T, K, J)
    S̃_0     = zeros(T, K)
    S̃     = zeros(T, K, J)
    F̃_0     = zeros(T, K)
    F̃     = zeros(T, K, J)
    Ṽ_0     = zeros(T, K)
    Ṽ     = zeros(T, K, J)
    Q̃_0     = Matrix{T}(undef, N, K)
    fill!(Q̃_0, zero(T))
    Q̃_kj_array = Array{Matrix{T},1}(undef, J)
    for j in 1:J
        Q̃_kj_array[j] = Matrix{T}(undef, N, K)
        fill!(Q̃_kj_array[j], zero(T))
    end
    
    U_0 = Array{T,3}(undef, N, B, K)
    fill!(U_0, zero(T))
    Ũ_0 = Array{T,3}(undef, N, B, K)
    fill!(Ũ_0, zero(T))
    HHtU_0 = Array{T,3}(undef, N, B, K)
    fill!(HHtU_0, zero(T))

    U_kj_array = Array{AbstractArray{T}, 1}(undef, J)
    Ũ_kj_array = Array{AbstractArray{T}, 1}(undef, J)
    mmap_U_kj_array!(U_kj_array, N, B, K, temp_dir_path)
    mmap_Ũ_kj_array!(Ũ_kj_array, N, B, K, temp_dir_path)

    HtU_jl    = Matrix{T}(undef, size(H, 2), B)
    HHtU_jl  = similar(randZ)

    ŨZ̃̃ = similar(Ũ_0)
    trPKₖPYstar_array = Array{T, 3}(undef, 1, 1, K)
    if tte === nothing # v0.2.2, unchanged
        if codes === nothing
            synthetic!(ystar1, ystar2, ỹ, δ, kmc, cec, cec2)
        else
            synthetic_stratified!(ystar1, ystar2, ỹ, δ, codes; TS = T)
        end
        ystar1 = convert(Vector{T}, ystar1)
        ystar2 = convert(Vector{T}, ystar2)
        d .= ystar2 .- ystar1.^2
        H̃ .= d .* H
    end
    rand!(Normal(), randZ)
    construct_randZ̃!(randZ̃, H, randZ)
    if tte === nothing # v0.2.2: the genotype side uses y₁⋆ itself (the same array, stored as before in TT)
        update_HHtystar!(HHtystar1, H, ystar1)
        ystar1 = convert(Vector{TT}, ystar1)
        ystar1_geno, ystar_built = ystar1, (TT[], TT[])
    end

    cvc{TT, T}(
        ỹ, δ, cr, model, datapath, temp_dir_path, N, Mtotal, C, K, J, B, M, M̃, M_k, M0_k, snpcols, maf_mat_jack,
        isfitted, sums_dirty, ϕg, ϕe, ϕ, ϕse, h2, h2se, h2k, h2kse, Jack,
        ϕg_nn, ϕe_nn, ϕ_nn, ϕse_nn, h2_nn, h2se_nn, h2k_nn, h2kse_nn, Jack_nn,
        ystar1, ystar2, ystar1_geno, ystar_built, km, kmc, cec, cec2, codes, centred, shift,
        ŷ, w, trYstarV,
        H, HHtystar1, H̃, d, randZ, randZ̃,
        L̃_0, L̃, R̃_0, R̃, S̃_0, S̃, F̃_0, F̃, Ṽ_0, Ṽ, 
        Q̃_0, Q̃_kj_array, 
        U_0, Ũ_0, HHtU_0,
        U_kj_array, Ũ_kj_array,
        HtU_jl, HHtU_jl, ŨZ̃̃, trPKₖPYstar_array,
        sa_array, sla_array
        )
end

function params_pt(m::cvc; nnls = false)
    if nnls
        pt_est_vec = [m.h2k_nn; m.h2_nn]
    else 
        pt_est_vec = [m.h2k; m.h2]
    end
    pt_est_vec
end

function params_se(m::cvc; nnls = false)
    if nnls
        se_est_vec = [m.h2kse_nn; m.h2se_nn]
    else 
        se_est_vec = [m.h2kse; m.h2se]
    end
    se_est_vec
end

function params(m::cvc; nnls = false)
    [params_pt(m; nnls = nnls); params_se(m; nnls = nnls)]
end

paramnames_pt(m::cvc) = [["h2_$k" for k in 1:m.K]; "h2_e"; "h2"]
paramnames_se(m::cvc) = [["h2_$(k)_se" for k in 1:m.K]; "h2_e_se"; "h2_se"]
paramnames(m::cvc) = [paramnames_pt(m); paramnames_se(m)]

function paramtable(m::cvc; nnls = false)
    if nnls
        pars = params(m; nnls)
    else
        pars = params(m; nnls)
    end
    hcat(paramnames(m), pars)
end

coefnames(m::cvc)= [["h2_$k" for k in 1:m.K]; "h2_e"; "h2"]

function coef(m::cvc; nnls = false)
    if nnls
        hcat([m.h2k_nn; m.h2_nn],[m.h2kse_nn; m.h2se_nn])
    else
        hcat([m.h2k; m.h2],[m.h2kse; m.h2se])
    end
end
nobs(m::cvc) = length(m.ỹ)
ncens(m::cvc) = nobs(m) - count(m.δ)
propcens(m::cvc) = m.model == :tte ? round(ncens(m) / nobs(m), sigdigits = 2) : 0
ngpred(m::cvc) = sum(m.M_k)
nfpred(m::cvc) = iszero(m.w) ? 0 : size(m.w, 2)
ngcomp(m::cvc) = m.K

function coeftable(m::cvc; nnls = false)
    if nnls
        mcoefs = coef(m; nnls)
    else
        mcoefs = coef(m)
    end
    StatsModels.CoefTable(
        mcoefs,
        ["Estimate", "SE"],
        coefnames(m)
        )
end

function Base.show(io::IO, m::cvc)
    if !m.isfitted[1]
        @warn("The model has not been fit.")
        return nothing
    end
    println(io)
    println(io, "Censored variance component model by synthetic variables")
    println(io)
    println(io, "Number of observations: $(nobs(m))")
    println(io, "Right-censored: $(ncens(m)) ($(round(propcens(m) * 100, digits = 2))% of observations)")
    if m.strata === nothing
        println(io, "Censoring distribution: marginal Kaplan–Meier")
    else
        println(io, "Censoring distribution: Kaplan–Meier within $(length(unique(m.strata))) strata")
    end
    if m.model == :tte
        println(io, m.centred ?
            "Times centred at their mean, $(@sprintf("%.6g", m.shift)) (the covariates have a constant column or span the constant vector)" :
            "Times not centred: the covariates neither have a constant column nor span the constant vector")
    end
    println(io, "Number of genotypes: $(ngpred(m))")
    sum(m.M0_k) > 0 && println(io, "Genotypes with zero variance in the sample: $(sum(m.M0_k)) (excluded)")
    println(io, "Number of covariates: $(nfpred(m)) (including the intercept)")
    println(io, "Number of genetic components: $(ngcomp(m))")
    println(io)
    println(io, "Regression coefficients without nonnegativity constraints:")
    show(io, coeftable(m))
    println(io)
    println(io)
    println(io, "Regression coefficients with nonnegativity constraints:")
    show(io, coeftable(m; nnls = true))
    println(io)
end

function get_start_end_Gₖʲ(m::cvc, k, j)
    s = j == m.J ? m.M_k[k] - m.M[k,j] + 1 : 1 + (j - 1) * m.M[k,j]
    e = s + m.M[k,j] - 1
    s, e
end

function update_maf_mat_jack!(m::cvc{TT, T}) where {TT, T}
    mafk_array = Array{Vector{T}, 1}(undef, m.K)
    for k in 1:m.K
        mafk_array[k] = maf(m.sa_array[k])[m.snpcols[k]]
    end
    maf_sum_k = sum.(mafk_array)
    temp_mat = Matrix{T}(undef, m.J, m.K)
    for k in 1:m.K
        for j in 1:m.J
            s, e = get_start_end_Gₖʲ(m, k, j)
            temp_mat[j,k] = sum(@view(mafk_array[k][s:e]))
        end
    end
    temp_mat .= (Transpose(maf_sum_k) .- temp_mat) ./ Transpose(m.M̃)
    copyto!(m.maf_mat_jack, Transpose(temp_mat))
    @views m.maf_mat_jack[:, m.J + 1] .= maf_sum_k ./ m.M_k
    return m.maf_mat_jack
end

function __set_estimates!(
    m::cvc{TT, T},
    nnls::Bool,
    Jack::Matrix{T},
    h2_rowvec::Matrix{T},
    h2e_rowvec::Matrix{T},
    H2::Matrix{T},
    E::Matrix{T},
    B::Matrix{T}
    ) where {TT, T}
    if nnls
        m.ϕg_nn .= Jack[1:m.K, m.J + 1]
        m.ϕe_nn .= Jack[m.K+1, m.J + 1]
        m.ϕ_nn .= [m.ϕg_nn ; m.ϕe_nn]
        copyto!(m.ϕse_nn, std(@view(Jack[:, 1:m.J]), dims = 2, corrected = false) .* sqrt(m.J - 1))
        m.h2_nn .= h2_rowvec[1, m.J + 1]
        m.h2se_nn .= std(@view(h2_rowvec[1, 1:m.J]), corrected = false) .* sqrt(m.J - 1)
        copyto!(m.h2k_nn, @view(H2[:, m.J+1]))
        m.h2k_nn[m.K + 1] = h2e_rowvec[1, m.J + 1]
        copyto!(m.h2kse_nn, std(@view(H2[:,1:m.J]), dims = 2, corrected = false) .* sqrt(m.J - 1))
        m.h2kse_nn[m.K + 1] = std(@view(h2e_rowvec[1, 1:m.J]), corrected = false) * sqrt(m.J - 1)
    else
        m.ϕg .= Jack[1:m.K, m.J + 1]
        m.ϕe .= Jack[m.K+1, m.J + 1]
        m.ϕ .= [m.ϕg ; m.ϕe]
        copyto!(m.ϕse, std(@view(Jack[:, 1:m.J]), dims = 2, corrected = false) .* sqrt(m.J - 1))
        m.h2 .= h2_rowvec[1, m.J + 1]
        m.h2se .= std(@view(h2_rowvec[1, 1:m.J]), corrected = false) .* sqrt(m.J - 1)
        copyto!(m.h2k, @view(H2[:, m.J+1]))
        m.h2k[m.K + 1] = h2e_rowvec[1, m.J + 1]
        copyto!(m.h2kse, std(@view(H2[:,1:m.J]), dims = 2, corrected = false) .* sqrt(m.J - 1))
        m.h2kse[m.K + 1] = std(@view(h2e_rowvec[1, 1:m.J]), corrected = false) * sqrt(m.J - 1)
    end
end

function _set_estimates!(
    m::cvc{TT, T},
    nnls::Bool;
    overlap_annot::Bool = false,
    Ĩ::Matrix{T} = Matrix{T}(undef, sum(m.M_k), m.K)
    ) where {TT, T}
    if nnls
        Jack = m.Jack_nn
    else
        Jack = m.Jack
    end
    𝚽g = @view(Jack[1:m.K, :])
    totalgvar_rowvec = sum(𝚽g, dims = 1)
    totalvar_rowvec = sum(Jack, dims = 1)
    totalevar_rowvec = totalvar_rowvec .- totalgvar_rowvec
    h2_rowvec = Matrix{T}(undef, 1, m.J + 1)
    h2_rowvec .= totalgvar_rowvec ./ totalvar_rowvec
    h2e_rowvec = Matrix{T}(undef, 1, m.J + 1)
    h2e_rowvec .= totalevar_rowvec ./ totalvar_rowvec
    M̃plus = hcat(m.M̃, m.M_k)
    M_rowvec = sum(M̃plus, dims = 1)
    H2 = similar(𝚽g)
    if !overlap_annot
        H2 .= 𝚽g ./ totalvar_rowvec
    else
        p = sum(m.M_k)
        Ĩ𝚽g = Matrix{T}(undef, p, m.J + 1) # we want to import Ĩ as memory-mapped array
        mul!(Ĩ𝚽g, Ĩ, 𝚽g)
        𝚽tildeg = similar(𝚽g)
        𝚽tildeg .= 𝚽tildeg ./ M̃plus
        mul!(𝚽tildeg, transpose(Ĩ), Ĩ𝚽g)
        H2 .= 𝚽tildeg ./ totalvar_rowvec
    end
    E = H2 ./ h2_rowvec ./ M̃plus .* M_rowvec
    update_maf_mat_jack!(m)
    B = (H2 .* totalvar_rowvec) ./ M̃plus ./ (2 .* m.maf_mat_jack .* (1 .- m.maf_mat_jack))
    
    __set_estimates!(m, nnls, Jack, h2_rowvec, h2e_rowvec, H2, E, B)
end

function set_estimates!(m::cvc{TT, T}) where {TT, T}
    _set_estimates!(m, false)
    _set_estimates!(m, true)
end

include("fit.jl")
include("working_array.jl")
include("routine.jl")

end
