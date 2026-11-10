### Code adapted from https://github.com/Hua-Zhou/CensoredLinearModels.jl ###

"""
    KaplanMeier

An immutable type containing survivor function estimates computed
using the Kaplan-Meier method.

The type has the following fields:  
* `times`   : Distinct event times
* `nevents` : Number of observed events at each time
* `ncensor` : Number of right censored events at each time
* `natrisk` : Size of the risk set at each time
* `survival`: Estimate of the survival probability at each time
* `stderr`  : Standard error of the log survivor function at each time

Use `KaplanMeier(times, status)` to compute the estimates and construct
this type.
"""
struct KaplanMeier{TT <: Real, TS <: Real}
    # ordered unique times from smallest to largest
    times    :: Vector{TT}
    # number of failures at tᵢ
    nevents  :: Vector{Int}
    # number of censored subjects in [tᵢ, tᵢ₊₁) (censored_first = true: those
    # at a time with failures count at the time before it)
    ncensor  :: Vector{Int}
    # number of subjects at risk for failing instantaneously prior to tᵢ,
    # including failures at tᵢ (censored_first = true: and excluding the
    # censored at tᵢ)
    natrisk  :: Vector{Int}
    # survival estimate (right-continuous)
    survival :: Vector{TS}
    # standard error of log(survival)
    stderr   :: Vector{TS}
end

"""
    KaplanMeier(times, status; TS = Float64, fit = true, censored_first = false)

Kaplan–Meier estimate of the survival function of the `times` whose `status` is `true` (the events); the `times` whose
`status` is `false` are right censored. `TS` is the element type of `survival` and `stderr`. The jump at the largest
time is never applied: its events count in `nevents[end]`, but `survival[end]` and `stderr[end]` are the estimates
just before it.

`censored_first` orders the events and the censored observations at the same time:

* `false` (default): the censored observations at a time stay in the risk set of the events at that time. This is the
  usual convention, and the right one for the event time T observed as ỹ = min(T, C) with δ = 1{T ≤ C}:
  `KaplanMeier(ỹ, δ)`.
* `true`: the censored observations at a time leave the risk set before the events at that time are counted, as if
  they occurred just before them. Use it for the censoring time C, whose curve is computed with the status flipped:
  `KaplanMeier(ỹ, .!δ; censored_first = true)`. With δ = 1{T ≤ C}, an event at t (T = t ≤ C) is not at risk of an
  observed censoring at t, which needs C = t < T, so the hazard of C at t is the number censored at t divided by the
  number with ỹ ≥ t less the events at t. The default convention would multiply this hazard by 1 − λ_T(t), with λ_T(t)
  the hazard of T at t, and overestimate the censoring survival curve after every time at which events and censorings
  tie.

With `censored_first = true`, the observations with `status = false` at a time `times[i]` with events are left out of
`natrisk[i]` and counted in `ncensor[i - 1]` rather than `ncensor[i]` (in neither when `i = 1`, like the censored
observations before the first event time). Under both conventions, `survival[i]` is the product of
`1 - nevents[j] / natrisk[j]` over `j ≤ i` (`j < i` at the largest time), `stderr[i]` is Greenwood's formula with the
same risk sets, and `natrisk[i + 1] == natrisk[i] - nevents[i] - ncensor[i]`. The `censored_first = true` estimate
equals the default one on data in which every time with `status = true` is moved up by less than the smallest gap
between distinct times, except that `times` keeps the original values. When no time has both an observation with
`status = true` and one with `status = false`, the two conventions give identical results.
"""
function KaplanMeier(
    times  :: AbstractVector{TT}, 
    status :: Union{Vector{Bool}, BitVector, SubArray{Bool}};
    TS :: Type = Float64,
    fit :: Bool = true,
    censored_first :: Bool = false
    ) where TT <: Real
    n  = length(times)
    km = KaplanMeier{TT, TS}(
        sizehint!(TT[], n),
        sizehint!(Int[], n), 
        sizehint!(Int[], n),
        sizehint!(Int[], n), 
        sizehint!(TS[], n), 
        sizehint!(TS[], n)
        )
    if fit
        p  = sortperm(times)
        t  = times[p]
        s  = status[p]
        _fit!(km, t, s; censored_first = censored_first)
    end
    km
end

"""
    _fit!(km, tte, status; censored_first = false)

Kaplan-Meier estimator, assuming `tte` is sorted and does not include baseline 
time. See `KaplanMeier` for `censored_first`.
"""
function _fit!(
    km     :: KaplanMeier{TT, TS},
    tte    :: AbstractVector{TT},
    status :: Union{Vector{Bool}, BitVector};
    censored_first :: Bool = false
    ) where {TT <: Real, TS <: Real}
    empty!(km.times)
    empty!(km.nevents)
    empty!(km.ncensor)
    empty!(km.natrisk)
    empty!(km.survival)
    empty!(km.stderr)
    nobs = length(tte)
    dᵢ = 0        # Number of observed events at time t
    cᵢ = 0        # Number of censored events at time t
    nᵢ = nobs     # Number remaining at risk at time t
    es = one(TS)  # Estimator starting point
    gw = zero(TS) # Standard Error starting point
    t_prev = typemin(TT)
    @inbounds for i in 1:nobs
        t = tte[i]
        s = status[i]
        # aggregate over tied times
        if t == t_prev
            dᵢ += s
            cᵢ += !s
            continue
        end
        # new distinct time
        if t_prev ≠ typemin(TT)
            if dᵢ > 0
                censored_first && ((nᵢ, cᵢ) = _censored_first!(km, nᵢ, cᵢ))
                es *= 1 - dᵢ / nᵢ
                gw += dᵢ / (nᵢ * (nᵢ - dᵢ))
                push!(km.times   , t_prev)
                push!(km.nevents , dᵢ)
                push!(km.ncensor , cᵢ)
                push!(km.natrisk , nᵢ)
                push!(km.survival, es)
                push!(km.stderr  , sqrt(gw))
            else # dᵢ == 0
                isempty(km.ncensor) || (km.ncensor[end] += cᵢ)
            end
        end
        nᵢ -= dᵢ + cᵢ
        dᵢ = Int(s)
        cᵢ = Int(!s)
        t_prev = t
    end
    # We need to do this one more time to capture the last time
    # since everything in the loop is lagged (its jump is not applied)
    censored_first && dᵢ > 0 && ((nᵢ, cᵢ) = _censored_first!(km, nᵢ, cᵢ))
    push!(km.times   , t_prev)
    push!(km.nevents , dᵢ)
    push!(km.ncensor , cᵢ)
    push!(km.natrisk , nᵢ)
    push!(km.survival, es)
    push!(km.stderr  , sqrt(gw))
    km
end

# censored_first: the cᵢ censored observations at a time with nᵢ at risk and events leave the risk set before the
# events, as if they occurred just before them, so they count in the ncensor of the preceding time (in none before the
# first). Returns the risk set of the events and cᵢ = 0. A no-op when cᵢ = 0.
function _censored_first!(km::KaplanMeier, nᵢ::Int, cᵢ::Int)
    isempty(km.ncensor) || (km.ncensor[end] += cᵢ)
    nᵢ - cᵢ, 0
end

length(km::KaplanMeier) = length(km.times)

"""
    survival(km, t)

Return probability of `T>t` based on the KaplanMeier estimate `km`.
"""
function survival(km::KaplanMeier, t::Real)
    idx = searchsortedlast(km.times, t)
    idx == 0 ? one(eltype(km.survival)) : km.survival[idx]
end

"""
    meanvar(km::KaplanMeier)

Calculate the mean and variance from Kaplan-Meier estimate of a distribution.
"""
function meanvar(km::KaplanMeier)
    μ  = km.times[1] * (1 - km.survival[1])
    σ² = km.times[1] * μ
    @inbounds for j in 2:length(km.times)
        px  = km.times[j] * (km.survival[j - 1] - km.survival[j])
        μ  += px
        σ² += km.times[j] * px
    end
    # if last survival probability > 0, assume it's 0
    if km.survival[end] > 0
        px  = km.times[end] * km.survival[end]
        μ  += px
        σ² += km.times[end] * px
    end
    σ² -= abs2(μ)
    μ, σ²
end

"""
    intgrl!(out, km)

Overwrite `out[i]` by the integral `∫ I(t ≤ km.times[i]) G(t) / (1 - G(t)) dt`. 
This is the term adding to the observed value `zᵢ` in Leurgan's method.
"""
function intgrl!(out::AbstractVector, km::KaplanMeier)
    # out[j] = ∫ I(km.times[j] ≥ t) G(t) / (1 - G(t)) dt
    out[1] = 0
    @inbounds for j in 2:length(km)
        # start integration only when survival probability is < 1
        if km.survival[j - 1] == 1
            out[j] = 0
        else
            out[j] = out[j - 1] + (1 - km.survival[j - 1]) *
                (km.times[j] - km.times[j - 1]) / km.survival[j - 1]
        end
    end
    out
end

intgrl(km::KaplanMeier) = intgrl!(similar(km.survival), km)

"""
    intgrl2!(out, km)

Overwrite `out[i]` by the integral `∫ I(t ≤ km.times[i]) 2tG(t) / (1 - G(t)) dt`. 
This is the term adding to the observed value `zᵢ²` in Leurgan's method.
"""
function intgrl2!(out::AbstractVector, km::KaplanMeier)
    # out[j] = ∫ I(km.times[j] ≥ t) 2t G(t) / (1 - G(t)) dt
    out[1] = 0
    @inbounds for j in 2:length(km)
        # start integration only when survival probability is < 1
        if km.survival[j - 1] == 1
            out[j] = 0
        else
            out[j] = out[j - 1] + (1 - km.survival[j - 1]) * 
                    (km.times[j]^2 - km.times[j - 1]^2) / km.survival[j - 1]
        end
    end
    out
end

intgrl2(km::KaplanMeier) = intgrl2!(similar(km.survival), km)