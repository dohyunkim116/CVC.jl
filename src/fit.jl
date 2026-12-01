"""
    fit_me!(m::cvc)

# Positional arguments
- `m::cvc`: A `cvc` object.

# Keyword arguments
- `sla::Bool`: whether to use SnpLinAlg object for linear algera or not (default: false)
- `temp_dir_rm::Bool`: whether to remove the temporary directory or not (default: true)

# Output
- A concatenated vector of the following:
- `ϕ::Vector`: estimates of K + 1 components where K is the number of genetic components
- `h²::Vector`: a narrow-sense heritability estimate (one-element vector)
- `h²se::Vector`: block jacknife standard error estimate of h²
- `ϕ_nn::Vector`: estimates of K + 1 components with nonnegative constraints
- `h²_nn::Vector`: a narrow-sense heritability estimate with nonnegative constraints (one-element vector)
- `h²se_nn::Vector`: block jacknife standard error estimate of h² with nonnegative constraints

# Repeated calls
A call on an object that `fit_me!` was called on before (whether that call completed or was interrupted) first sets
every sum of the genotype side back to zero, as `cvc()` left them, so on an unchanged object it returns what its first
call returned. The first call after `cvc()` has nothing to reset. (Before v0.3.0 a second call added its sums to those
of the first.) Each call marks the object not fitted when it starts (after the check below) and fitted when it
completes. After an interrupted call `m.isfitted[1]` is false; the estimate fields are those of a completed fit only
while it is true.

# Model `:tte`
`cvc()` computed tr(Y⋆V) and the vector the genotype side uses in place of y₁⋆ (Vy₁⋆, `m.ystar1_geno`) from
`m.ystar1` and `m.ystar2`. Before any work, `fit_me!` throws an `ArgumentError` if either differs from the values
`cvc()` computed (an exact comparison with copies that `cvc()` kept); build a new object with `cvc()` instead. A refused
call leaves the object as it was. For other values of `model` there is no such check: as in v0.2.2, `fit_me!`
recomputes tr(Y⋆V) from `m.ystar1` and `m.ystar2` and the genotype side uses `m.ystar1` as it is, while D, DH and
HHᵀy₁⋆ (`m.d`, `m.H̃`, `m.HHtystar1`) stay as `cvc()` computed them.
"""
function fit_me!(
    m          :: cvc{TT, T};
    sla        ::Bool = false,
    temp_dir_rm::Bool = true
    ) where {TT, T}
    begin_fit!(m)
    for k in 1:m.K
        wa = working_array(m, k)
        for j in 1:m.J
            add_block!(m, wa, k, j, sla)
        end
    end
    update_HHtU_k0!(m)

    # finalize the updates
    m.L̃ .+= m.L̃_0
    m.R̃ .+= m.R̃_0
    m.S̃ .+= m.S̃_0
    m.F̃ .+= m.F̃_0
    m.Ṽ .+= m.Ṽ_0

    for j in 1:m.J
        m.Q̃_kj_array[j] .+= m.Q̃_0
        m.U_kj_array[j] .+= m.U_0
        m.Ũ_kj_array[j] .+= m.Ũ_0
    end
    
    update_trYstarV!(m)
    swa = solve_working_array(m)
    # solve normal equations
    for j in 1:(m.J + 1)
        solve!(m, swa, j)
    end

    set_estimates!(m)
    m.isfitted[1] = true
    if temp_dir_rm
        rm.(readdir(m.temp_dir, join=true), recursive = true)
        #run(`rmdir $(m.temp_dir)`)
        #rm(m.temp_dir; recursive = true)
    end
    [m.ϕ; m.h2; m.h2se; m.ϕ_nn; m.h2_nn; m.h2se_nn]
end

# Model :tte: cvc() computed tr(Y⋆V) and ystar1_geno (Vy₁⋆) from ystar1 and ystar2; refuse to fit if either changed
function check_trait_side(m::cvc)
    for (name, now, built) in (("ystar1", m.ystar1, m.ystar_built[1]), ("ystar2", m.ystar2, m.ystar_built[2]))
        isequal(now, built) || throw(ArgumentError("fit_me!: m.$name differs from the values cvc() computed. " *
            "tr(Y⋆V) and the vector the genotype side uses (Vy₁⋆) were fixed from them when the object was built; " *
            "build a new object with cvc()"))
    end
    nothing
end

# The sums that block j of partition k adds, in the order fit_me! has always used
function add_block!(m::cvc, wa, k::Int, j::Int, sla::Bool) # wa: the working_array of partition k
    update_Xₖʲ!(m, wa, k, j, sla)
    update_L̃!(m, wa, k, j, sla)
    update_R̃!(m, wa, k, j, sla)
    update_S̃!(m, wa, k, j)
    update_F̃!(m, wa, k, j, sla)
    update_Ṽ!(m, wa, k, j, sla)
    update_U!(m, wa, k, j, sla)
    update_Ũ!(m, wa, k, j, sla)
    update_Q̃!(m, wa, k, j, sla)
    m
end

# What fit_me! does before any work. Model :tte: refuse a changed trait side (a refused call leaves the object as it
# was). Every model: the object is marked not fitted until this call completes, so a call that stops part-way leaves it
# marked not fitted; sums_dirty is set before the first sum is written and only cvc() makes it false, so a call that
# follows any earlier call (completed, or interrupted at any point, including inside the reset) zeroes every sum first,
# whatever values the sums hold; the first call after cvc() has nothing to reset.
function begin_fit!(m::cvc)
    m.model == :tte && check_trait_side(m)
    m.isfitted[1] = false
    m.sums_dirty[1] && reset_accumulators!(m)
    m.sums_dirty[1] = true
    m
end

# Zero the sums kept for jackknife block j
function zero_block_sums!(m::cvc{TT, T}, j::Int) where {TT, T}
    fill!(m.Q̃_kj_array[j], zero(T))
    fill!(m.U_kj_array[j], zero(T))
    fill!(m.Ũ_kj_array[j], zero(T))
    m
end

# Set every sum of the genotype side back to zero, as cvc() left them: the sums of each block first, then those of the
# full sample (U_0 and L̃_0 last, as each block writes them first)
function reset_accumulators!(m::cvc{TT, T}) where {TT, T}
    for j in 1:m.J
        zero_block_sums!(m, j)
    end
    for A in (m.Q̃_0, m.Ũ_0, m.Ṽ_0, m.Ṽ, m.F̃_0, m.F̃, m.S̃_0, m.S̃, m.R̃_0, m.R̃, m.L̃, m.U_0, m.L̃_0)
        fill!(A, zero(T))
    end
    m
end