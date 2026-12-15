const MIN_WATER_MASS = 1e-10
const _BALANCE_ATOL = 1e-12
const _BALANCE_RTOL = 1e-8
const _SI_ATOL = 1e-10

"""
Extensive equilibrium problem. All inputs are in moles, independent of the water-mass coordinate.
`si_inputs` retains the original phase targets, `si_targets` holds the converted fugacity targets, and `phase_start` supplies the initial guess.
"""
struct ExtensiveProblem{T<:Real}
    tc::T
    patm::T
    b_elements::Vector{T}
    B_O::T
    B_H2O::T
    Q_target::T
    si_targets::Vector{T}
    si_inputs::Vector{T}
    fixed_pH::Bool
    pH_prescribed::T
    charge_element_idx::Int
    fixed_water_mass::Bool
    mass_water_prescribed::T
    pe_prescribed::T
    phase_active_mask::Vector{Bool}
    phase_start::Vector{T}
    redox_supported::Bool
    freeze_pe::Bool
    system::CompiledSystem
end

# Select the gas-phase branch using a closed-form real root, which supports Dual inputs.
@inline _real_cbrt(x) = iszero(_primal_value(x)) ? zero(x) : cbrt(x)

"""Pure-component Peng–Robinson fugacity coefficient. Use K for the critical temperature and atm for pressure."""
function pr_pure_fugacity_coeff(tc::Real, pc::Real, omega::Real, tk::Real, patm::Real)
    tc > 0 && pc > 0 && _primal_value(tk) > 0 && _primal_value(patm) >= 0 ||
        throw(DomainError((tc, pc, tk, patm), "Peng–Robinson requires positive critical parameters and temperature and nonnegative pressure"))
    iszero(_primal_value(patm)) && return one(tk + patm)
    reduced = tk / tc
    kappa = 0.37464 + omega * (1.54226 - 0.26992omega)
    alpha = (1 + kappa * (1 - sqrt(reduced)))^2
    A = 0.457235 * alpha * (patm / pc) / reduced^2
    B = 0.077796 * (patm / pc) / reduced
    a = B - 1
    b = A - 2B - 3B^2
    c = -A*B + B^2 + B^3
    p = b - a^2/3
    q = 2a^3/27 - a*b/3 + c
    discriminant = (q/2)^2 + (p/3)^3
    if _primal_value(discriminant) > 0
        root = sqrt(discriminant)
        Z = _real_cbrt(-q/2 + root) + _real_cbrt(-q/2 - root) - a/3
    elseif _primal_value(p) < 0
        radius = sqrt(-p/3)
        cosine = clamp(-q/(2radius^3), -1, 1)
        Z = 2radius * cos(acos(cosine)/3) - a/3
    else
        Z = -a/3
    end
    # Match the rounded √2 combinations in PHREEQC prep.cpp.
    quotient = 2.82842712 * B / (Z - 0.41421356*B)
    log_phi = Z - 1 - log(Z - B) - A/(2.828427*B) * log1p(quotient)
    return exp(clamp(log_phi, -4.6, 4.44))
end

"""Convert the base-10 log of a pure gas's target partial pressure to its fugacity target. Other phase targets are returned unchanged."""
function gas_equilibrium_si_target(sys::CompiledSystem, phase_idx::Integer,
                                   log10_p_target::Real, tc::Real)
    critical_t, critical_p, omega = sys.phase_pr[phase_idx]
    if sys.gas_phases[phase_idx] && critical_t > 0 && critical_p > 0
        phi = pr_pure_fugacity_coeff(critical_t, critical_p, omega, tc + 273.15, 10^log10_p_target)
        return log10_p_target + log10(phi)
    end
    return log10_p_target + zero(tc)
end

function ExtensiveProblem(sys::CompiledSystem; tc=25., patm=1., b_elements=zeros(nelements(sys)),
                          B_O=inv(GFW_WATER), B_H2O=0., Q_target=0.,
                          si_targets=zeros(nphases(sys)), fixed_pH=false, pH_prescribed=7.,
                          charge_element_idx=0, fixed_water_mass=false, mass_water_prescribed=1.,
                          pe_prescribed=4., phase_active_mask=trues(nphases(sys)),
                          phase_start=zeros(nphases(sys)), redox_supported=false, freeze_pe=false)
    length(b_elements) == nelements(sys) || throw(DimensionMismatch("element inventory length mismatch"))
    length(si_targets) == length(phase_active_mask) == length(phase_start) == nphases(sys) ||
        throw(DimensionMismatch("phase array length mismatch"))
    0 <= charge_element_idx <= nelements(sys) || throw(ArgumentError("invalid charge-balancing element index"))
    charge_element_idx != 0 && !fixed_pH &&
        throw(ArgumentError("a charge-balancing element and free pH cannot enforce the same charge constraint"))
    T = promote_type(typeof(tc), typeof(patm), eltype(b_elements), typeof(B_O), typeof(B_H2O),
                     typeof(Q_target), eltype(si_targets), typeof(pH_prescribed),
                     typeof(mass_water_prescribed), typeof(pe_prescribed), eltype(phase_start))
    target = T[gas_equilibrium_si_target(sys, i, si_targets[i], tc) for i in 1:nphases(sys)]
    return ExtensiveProblem{T}(tc, patm, Vector{T}(b_elements), B_O, B_H2O, Q_target,
                               target, Vector{T}(si_targets), fixed_pH, pH_prescribed,
                               charge_element_idx, fixed_water_mass, mass_water_prescribed,
                               pe_prescribed, Vector{Bool}(phase_active_mask), Vector{T}(phase_start),
                               redox_supported, freeze_pe, sys)
end

"""Build a fixed coordinate ordering from the boundary conditions. Fixed rows remain decoupled identity constraints."""
function CoordinateLayout(sys::CompiledSystem, prob::ExtensiveProblem;
                          freeze_pe::Bool=prob.freeze_pe || sys.redox_mode !== :free, ncp_scale::Real=1,
                          ncp::Symbol=:fb)
    ncp in (:fb, :min) || throw(ArgumentError("NCP must be :fb or :min"))
    prob.system === sys || throw(ArgumentError("extensive inventory does not match the compiled system"))
    isfinite(ncp_scale) && ncp_scale > 0 || throw(ArgumentError("NCP scale must be finite and positive"))
    n = nelements(sys)
    cb, mu, ah2o, mh2o = n+1, n+2, n+3, n+4
    mh = sys.redox_mode === :nonredox ? 0 : n+5
    start = (mh == 0 ? mh2o : mh) + 1
    pp = start:(start+nphases(sys)-1)
    lg = (last(pp)+1):(last(pp)+(sys.pitzer_mode ? length(sys.solutes) : 0))
    kinds = vcat(fill(:mb, n), [:cb, :mu, :ah2o, :mh2o])
    ids = vcat(collect(1:n), ones(Int, 4))
    fixed = vcat(falses(n), [prob.fixed_pH, false, false, prob.fixed_water_mass])
    if mh != 0
        push!(kinds, :mh)
        push!(ids, 1)
        push!(fixed, freeze_pe || sys.redox_mode === :fixed)
    end
    append!(kinds, fill(:pp, length(pp)))
    append!(ids, 1:length(pp))
    append!(fixed, .!prob.phase_active_mask)
    if sys.pitzer_mode
        append!(kinds, fill(:lg, length(lg)))
        append!(ids, sys.solutes)
        append!(fixed, falses(length(lg)))
    end
    # Estimate a phase mole scale from the available elements. A 1 mmol floor limits stiffness in the complementarity terms.
    phase_scales = Vector{Float64}(undef, length(pp))
    for p in eachindex(phase_scales)
        inventory = 1.0
        for i in 1:n
            amount = sys.phase_elem[i, p]
            if amount > 0 && i != prob.charge_element_idx
                inventory = min(inventory, _primal_value(prob.b_elements[i])/amount)
            end
        end
        phase_scales[p] = ncp_scale / max(1e-3, inventory)
    end
    return CoordinateLayout(kinds, ids, fixed, 1:n, cb, mu, ah2o, mh2o, mh, pp, lg,
                            prob.charge_element_idx, Float64(ncp_scale), phase_scales, ncp)
end

@inline function _positive_power10(x)
    return 10.0^x
end

"""Build the state from the coordinates in one pass, writing only to the caller's workspace."""
function evaluate_state!(ws::EquilibriumWorkspace{T}, x::AbstractVector{<:Real},
                         prob::ExtensiveProblem, sys::CompiledSystem, layout::CoordinateLayout) where T
    Base.require_one_based_indexing(x)
    length(x) == length(layout) || throw(DimensionMismatch("coordinate vector length mismatch"))
    @inbounds begin
        strength = x[layout.mu]
        aw = _positive_power10(x[layout.ah2o])
        water = _positive_power10(x[layout.mh2o])
        cache = ws.thermo_cache
        if cache !== nothing && prob.tc === cache.tc && prob.patm === cache.patm
            copyto!(ws.species_logk, cache.species)
            copyto!(ws.phase_logk, cache.phases)
        else
            calc_species_logk!(ws.species_logk, sys, prob.tc, prob.patm; I=strength)
            calc_phase_logk!(ws.phase_logk, sys, prob.tc, prob.patm; I=strength)
        end
        if sys.pitzer_mode
            fill!(ws.log10_gamma, zero(T))
            for (k, i) in enumerate(sys.solutes)
                ws.log10_gamma[i] = x[layout.lg[k]]
            end
        else
            _calc_nonpitzer_activity!(ws.log10_gamma, sys, strength, prob.tc, prob.patm)
        end

        ws.log10_a[1] = x[layout.ah2o]
        ws.log10_a[2] = x[layout.cb]
        n_special = 2
        if layout.mh != 0
            ws.log10_a[3] = x[layout.mh]
            n_special = 3
        end
        for i in layout.mb
            ws.log10_a[i+n_special] = x[i]
        end
        for i in (n_special+length(layout.mb)+1):nspecies(sys)
            value = ws.species_logk[i] / sys.self_stoich[i]
            for j in sys.dep_offsets[i]:(sys.dep_offsets[i+1]-1)
                value += sys.dep_coeffs[j] * ws.log10_a[sys.dep_indices[j]]
            end
            ws.log10_a[i] = value
        end
        ws.log10_m[1] = log10(inv(GFW_WATER))
        ws.molality[1] = inv(GFW_WATER)
        if layout.mh != 0
            ws.log10_m[3] = -50
            ws.molality[3] = 0
        end
        for i in sys.solutes
            logm = clamp(ws.log10_a[i] - ws.log10_gamma[i], -50, 50)
            ws.log10_m[i] = logm
            ws.molality[i] = _primal_value(logm) < -49 ? zero(T) : _positive_power10(logm)
        end
        aw_calc = if sys.pitzer_mode
            calc_pitzer_activity!(ws.pitzer_lg_calc::Vector{T}, sys, ws.molality,
                                  prob.tc, prob.patm, ws.pitzer_scratch::PitzerScratch{T})
        else
            aqueous_water_activity(sys, ws.molality)
        end
        for p in 1:nphases(sys)
            si = -ws.phase_logk[p]
            for j in sys.phase_offsets[p]:(sys.phase_offsets[p+1]-1)
                si += sys.phase_coeffs[j] * ws.log10_a[sys.phase_indices[j]]
            end
            ws.phase_si[p] = si
        end
    end
    return (; water, aw, strength, aw_calc)
end

@inline function _aq_dot(a, b)
    value = zero(eltype(b))
    @inbounds for i in eachindex(a, b)
        value += a[i]*b[i]
    end
    return value
end

@inline function _phase_dot(a, x, prob, pp)
    result = zero(eltype(x))
    @inbounds for i in eachindex(a)
        prob.phase_active_mask[i] && (result += a[i] * x[pp[i]])
    end
    return result
end

@inline function _fb_residual(a, b)
    iszero(_primal_value(a)) && iszero(_primal_value(b)) && return -a - b
    norm = hypot(a,b)
    # Avoid cancellation when the active or depleted branch lies far from the origin.
    if _primal_value(a) >= 0 && _primal_value(b) >= 0
        return -2a*b / (norm + a + b)
    end
    return norm - a - b
end

"""Write the unscaled physical residual. Treat the problem, coordinates, and compiled topology as read-only inputs."""
function residual!(r::AbstractVector, x::AbstractVector, prob::ExtensiveProblem,
                   sys::CompiledSystem, layout::CoordinateLayout, ws::EquilibriumWorkspace)
    Base.require_one_based_indexing(r, x)
    length(r) == length(layout) || throw(DimensionMismatch("residual vector length mismatch"))
    state = evaluate_state!(ws, x, prob, sys, layout)
    return _residual_from_state!(r, x, prob, sys, layout, ws, state)
end

@inline _min_residual(a, b) = _primal_value(a) <= _primal_value(b) ? -a : -b

function _residual_from_state!(r, x, prob, sys, layout, ws, state, phase_affinity=false)
    m, W = ws.molality, state.water
    charge = W * _aq_dot(sys.species_charge, m) - prob.Q_target
    @inbounds begin
        for e in layout.mb
            total = zero(eltype(m))
            for i in 1:nspecies(sys)
                total += sys.elem_matrix[e, i] * m[i]
            end
            total *= W
            for p in 1:nphases(sys)
                prob.phase_active_mask[p] && (total += sys.phase_elem[e, p] * x[layout.pp[p]])
            end
            r[e] = e == layout.charge_element_idx ? charge : total - prob.b_elements[e]
        end
        ionic = zero(eltype(m))
        for i in sys.solutes
            ionic += sys.species_charge[i]^2 * m[i] / 2
        end
        r[layout.cb] = prob.fixed_pH ? x[layout.cb] + prob.pH_prescribed : charge
        r[layout.mu] = state.strength - ionic
        r[layout.ah2o] = state.aw - state.aw_calc
        r[layout.mh2o] = if prob.fixed_water_mass
            x[layout.mh2o] - log10(prob.mass_water_prescribed)
        else
            W * _aq_dot(sys.species_o, m) + _phase_dot(sys.phase_o, x, prob, layout.pp) - prob.B_O
        end
        if layout.mh != 0
            r[layout.mh] = if layout.fixed[layout.mh]
                x[layout.mh] + prob.pe_prescribed
            else
                W * _aq_dot(sys.species_q, m) + _phase_dot(sys.phase_q, x, prob, layout.pp) - prob.B_H2O
            end
        end
        for (p, i) in enumerate(layout.pp)
            r[i] = if prob.phase_active_mask[p]
                a = layout.phase_scales[p] * x[i]
                b = prob.si_targets[p] - ws.phase_si[p]
                phase_affinity ? -b : layout.ncp === :min ? _min_residual(a, b) : _fb_residual(a, b)
            else
                x[i]
            end
        end
        if sys.pitzer_mode
            lg = ws.pitzer_lg_calc::typeof(ws.log10_gamma)
            for (j, i) in enumerate(sys.solutes)
                k = layout.lg[j]
                r[k] = x[k] - lg[i]
            end
        end
    end
    return r
end

@inline _balance_tolerance(target, water) = _BALANCE_ATOL*max(water, 1) + _BALANCE_RTOL*abs(target)

function _row_tolerance(i, W, prob, layout)
    if i in layout.mb
        target = i == layout.charge_element_idx ? prob.Q_target : prob.b_elements[i]
        return _balance_tolerance(target, W)
    elseif i == layout.cb && !prob.fixed_pH
        return _balance_tolerance(prob.Q_target, W)
    elseif i == layout.mh2o && !prob.fixed_water_mass
        return _balance_tolerance(prob.B_O, W)
    elseif i == layout.mh && !layout.fixed[i]
        return _balance_tolerance(prob.B_H2O, W)
    end
    return 1e-10
end

const _AW_UPPER_TOL = 1e-6

@inline _water_activity_feasible(aw) = 0 < _primal_value(aw) <= 1 + _AW_UPPER_TOL

function _physical_check(r, x, prob, layout, ws)
    W = _positive_power10(x[layout.mh2o])
    isfinite(W) && _primal_value(W) >= MIN_WATER_MASS &&
        _water_activity_feasible(_positive_power10(x[layout.ah2o])) && _primal_value(x[layout.mu]) > 0 &&
        all(isfinite, r) && all(isfinite, x) || return false
    for i in eachindex(r)
        i in layout.pp && continue
        abs(r[i]) <= _row_tolerance(i, W, prob, layout) || return false
    end
    for (p, i) in enumerate(layout.pp)
        n = x[i]
        n >= -_BALANCE_ATOL || return false
        if prob.phase_active_mask[p]
            delta = ws.phase_si[p] - prob.si_targets[p]
            delta <= _SI_ATOL && (n <= _BALANCE_ATOL || abs(delta) <= _SI_ATOL) || return false
        else
            abs(n) <= _BALANCE_ATOL || return false
        end
    end
    return true
end

"""Independently check the physical equations and complementarity inequalities using residuals in their original units."""
function physical_convergence_check(x, prob, sys, layout, ws)
    r = similar(x, eltype(ws.molality))
    residual!(r, x, prob, sys, layout, ws)
    return _physical_check(r, x, prob, layout, ws)
end
