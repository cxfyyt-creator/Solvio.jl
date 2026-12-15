"""
    species_log10_gamma(z, gflag, dha, dhb, I, dh_A, dh_B)

Return the base-10 log of the activity coefficient for the standard model. At nonpositive ionic strength, use the dilute limit with a finite zero tangent.
"""
@inline function species_log10_gamma(z::Real, gflag::Integer, dha::Real, dhb::Real,
                                    I::Real, dh_A::Real, dh_B::Real)
    neutral = zero(I + dh_A + dh_B + z + dha + dhb)
    _primal_value(I) > 0 && gflag != 3 || return neutral
    gflag == 0 && return dhb * I + neutral
    root = sqrt(I)
    scale = -dh_A * z^2
    gflag == 1 && return scale * (root / (1 + root) - 0.3I) + neutral
    gflag == 2 && return scale * root / (1 + dha * dh_B * root) + dhb * I + neutral
    throw(ArgumentError("unknown activity model flag $gflag"))
end

"""Linear water activity for the standard model, summed over compiled solute indices."""
function aqueous_water_activity(sys::CompiledSystem, molality::AbstractVector{T}) where {T<:Real}
    Base.require_one_based_indexing(molality)
    length(molality) == nspecies(sys) || throw(DimensionMismatch("molality vector length does not match the species count"))
    total = zero(T)
    @inbounds for i in sys.solutes
        total += molality[i]
    end
    return one(T) - AH2O_FACTOR * total
end

"""Compute log10 γ in place for the Davies, extended Debye–Hückel, and neutral-species salting-out models."""
function calc_standard_activity!(out::AbstractVector{T}, sys::CompiledSystem,
                                 I::Real, dh_A::Real, dh_B::Real) where {T<:Real}
    Base.require_one_based_indexing(out)
    length(out) == nspecies(sys) || throw(DimensionMismatch("activity coefficient output length does not match the species count"))
    fill!(out, zero(T))
    @inbounds for i in sys.solutes
        out[i] = species_log10_gamma(sys.species_charge[i], sys.gflag[i],
                                    sys.dha[i], sys.dhb[i], I, dh_A, dh_B)
    end
    return out
end

@inline _llnl_interpolate(values, lo, f) = values[lo] + f * (values[lo+1] - values[lo])

"""Compute log10 γ in place for the PHREEQC LLNL B-dot model and Drummond CO₂ correction."""
function calc_llnl_activity!(out::AbstractVector{T}, sys::CompiledSystem,
                             I::Real, tc::Real, patm::Real) where {T<:Real}
    Base.require_one_based_indexing(out)
    length(out) == nspecies(sys) || throw(DimensionMismatch("activity coefficient output length does not match the species count"))
    validate_tp(tc, patm)
    table = sys.database.llnl::LLNLActivityParameters
    nodes = table.temperatures
    t = _primal_value(tc)
    first(nodes) <= t <= last(nodes) || throw(DomainError(t, "temperature outside the LLNL activity table range"))
    lo = min(searchsortedlast(nodes, t), length(nodes) - 1)
    f = (tc - nodes[lo]) / (nodes[lo+1] - nodes[lo])
    A = _llnl_interpolate(table.dh_a, lo, f)
    B = _llnl_interpolate(table.dh_b, lo, f)
    bdot = _llnl_interpolate(table.bdot, lo, f)
    Ieff = _primal_value(I) > 0 ? I : zero(I)
    root = _primal_value(Ieff) > 0 ? sqrt(Ieff) : zero(Ieff)
    tk = tc + 273.15
    p1, p2, p3, p4, p5 = table.co2_coefs
    co2 = ((p1 + p2*tk + p3/tk)*Ieff - (p4 + p5*tk)*(Ieff/(1 + Ieff))) / LN10
    dh = debye_huckel_params(tc, patm)
    fill!(out, zero(T))
    @inbounds for i in sys.solutes
        z = sys.species_charge[i]
        flag = sys.llnl_gflags[i]
        out[i] = if flag == 7
            iszero(z) ? zero(T) : -A * root * z^2 / (1 + sys.dha[i]*B*root) + bdot*Ieff
        elseif flag == 8
            co2
        else
            species_log10_gamma(z, sys.gflag[i], sys.dha[i], sys.dhb[i], I, dh.A, dh.B)
        end
    end
    return out
end

@inline function _calc_nonpitzer_activity!(out, sys, I, tc, patm)
    sys.llnl_mode && return calc_llnl_activity!(out, sys, I, tc, patm)
    dh = debye_huckel_params(tc, patm)
    return calc_standard_activity!(out, sys, I, dh.A, dh.B)
end

"""Task-local Pitzer scratch space with the same scalar type T as the caller's output."""
struct PitzerScratch{T<:Real}
    param_vals::Vector{T}
    ln_gamma::Vector{T}
end

@inline _pitzer_parameter_count(sys) = length(sys.pitzer_params) + length(sys.macinnes_virtual_params)
@inline _pitzer_reference_chloride(sys) =
    sys.macinnes !== nothing && iszero(sys.chloride_index) ? nspecies(sys) + 1 : sys.chloride_index

PitzerScratch{T}(sys::CompiledSystem) where {T<:Real} =
    PitzerScratch(zeros(T, _pitzer_parameter_count(sys)), zeros(T, max(nspecies(sys), _pitzer_reference_chloride(sys))))
PitzerScratch(sys::CompiledSystem, ::Type{T}=Float64) where {T<:Real} = PitzerScratch{T}(sys)

@inline function _pitzer_temperature(coeffs, tk)
    dt = tk - T_REF_K
    invt = inv(tk)
    invref = inv(T_REF_K)
    return _coefficient(coeffs, 1) + _coefficient(coeffs, 2) * (invt - invref) +
           _coefficient(coeffs, 3) * log1p(dt / T_REF_K) + _coefficient(coeffs, 4) * dt +
           _coefficient(coeffs, 5) * dt * (tk + T_REF_K) +
           _coefficient(coeffs, 6) * (invt - invref) * (invt + invref)
end

# The second result is y G′(y)/2. At small y, evaluate each series separately to avoid cancellation.
@inline function _pitzer_g_gp(y)
    if abs(_primal_value(y)) <= 0.125
        power = one(y)
        g, gp = power, zero(y)
        for n in 1:12
            power *= -y / n
            term = 2 * power / (n + 2)
            g += term
            gp += (n / 2) * term
        end
        return g, gp
    end
    e = exp(-y)
    g = 2 * (-expm1(-y) - y * e) / (y * y)
    return g, e - g
end

# Use the Harvie approximation coefficients from PHREEQC v3.8.6 pitzer.cpp. A scalar
# Clenshaw recurrence evaluates J and xJ′ together without scratch arrays or nested AD.
const _PITZER_J_LOW = (
    1.925154014814667, -0.060076477753119, -0.029779077456514,
    -0.007299499690937, 0.000388260636404, 0.000636874599598,
    0.000036583601823, -0.000045036975204, -0.000004537895710,
    0.000002937706971, 0.000000396566462, -0.000000202099617,
    -0.000000025267769, 0.000000013522610, 0.000000001229405,
    -0.000000000821969, -0.000000000050847, 0.000000000046333,
    0.000000000001943, -0.000000000002563, -0.000000000010991,
)
const _PITZER_J_HIGH = (
    0.628023320520852, 0.462762985338493, 0.150044637187895,
    -0.028796057604906, -0.036552745910311, -0.001668087945272,
    0.006519840398744, 0.001130378079086, -0.000887171310131,
    -0.000242107641309, 0.000087294451594, 0.000034682122751,
    -0.000004583768938, -0.000003548684306, -0.000000250453880,
    0.000000216991779, 0.000000080779570, 0.000000004558555,
    -0.000000006944757, -0.000000002849257, 0.000000000237816,
)

@inline function _pitzer_j_chebyshev(x)
    if _primal_value(x) <= 1
        u = x^0.2
        arg, slope, coeffs = 4u - 2, 0.8u, _PITZER_J_LOW
    else
        u = x^(-0.1)
        arg, slope, coeffs = (40u - 22) / 9, -4u / 9, _PITZER_J_HIGH
    end
    b1 = b2 = d1 = d2 = zero(x)
    @inbounds for k in length(coeffs):-1:2
        bk = coeffs[k] + arg * b1 - b2
        dk = b1 + arg * d1 - d2
        b1, b2 = bk, b1
        d1, d2 = dk, d1
    end
    j = x / 4 - 1 + (coeffs[1] + arg * b1 - 2b2) / 2
    xjprime = x / 4 + slope * (b1 + arg * d1 - 2d2) / 2
    return j, xjprime
end

const _PITZER_J_TINY = 1e-4
const _PITZER_J_MATCH = _pitzer_j_chebyshev(_PITZER_J_TINY)

@inline function _pitzer_j(x)
    if _primal_value(x) < _PITZER_J_TINY
        # The small-argument form of x² log(x) matches the main approximation in value and first derivative.
        # This avoids amplification of rounding error in the Chebyshev constant by I⁻¹ at extreme dilution.
        ratio = x / _PITZER_J_TINY
        j0, xj0 = _PITZER_J_MATCH
        slope = xj0 - 2j0
        j = ratio^2 * (j0 + slope * log(ratio))
        return j, 2j + ratio^2 * slope
    end
    return _pitzer_j_chebyshev(x)
end

@inline function _debye_pitzer_f(aphi, root, b)
    return -aphi * (root / (1 + b * root) + 2log1p(b * root) / b)
end

@inline function _pitzer_dilute_terms(aphi, root, tk, patm)
    base = _debye_pitzer_f(aphi, root, 1.2)
    if _primal_value(patm) > 1
        shift1 = min(0.2, (7e-5 + 1.93e-9 * (tk - 250)^2) * patm)
        shift2 = min(0.2, (9.65e-10 * (tk - 263)^2.773) * patm^0.623)
        return base, _debye_pitzer_f(aphi, root, 1.2 - shift1), _debye_pitzer_f(aphi, root, 1.2 - shift2)
    end
    return base, base, base
end

@inline function _pitzer_macinnes_reference(reference, d1, root, strength, tk)
    b0, b1, c0 = reference
    g, gp = _pitzer_g_gp(2root)
    return d1 + 2strength * (_pitzer_temperature(b0, tk) + _pitzer_temperature(b1, tk) * (g + gp / 2)) +
           1.5 * strength^2 * _pitzer_temperature(c0, tk)
end

# A Pitzer index past the aqueous array is the zero-molality Cl⁻ reference.
@inline _pitzer_molality(m, i) = i <= length(m) ? @inbounds(m[i]) : zero(eltype(m))
@inline _pitzer_charge(z, i) = i <= length(z) ? @inbounds(z[i]) : -1.0

function _pitzer_parameter_sums!(gamma, vals, sys, m, tk, strength, root, big_z)
    f = csum = osmotic = zero(tk + big_z)
    charges = sys.species_charge
    positive_strength = _primal_value(strength) > 0
    k = 0
    @inbounds for params in (sys.pitzer_params, sys.macinnes_virtual_params), parameter in params
        k += 1
        vals[k] = p = _pitzer_temperature(parameter.coeffs, tk)
        i, j = parameter.species[1], parameter.species[2]
        mi, mj = _pitzer_molality(m, i), _pitzer_molality(m, j)
        product = mi * mj
        kind = parameter.kind
        if kind === :b0 || kind === :theta
            gamma[i] += 2p * mj
            gamma[j] += 2p * mi
            osmotic += p * product
        elseif kind === :b1 || kind === :b2
            y = parameter.alpha * root
            g, gp = _pitzer_g_gp(y)
            gamma[i] += 2p * g * mj
            gamma[j] += 2p * g * mi
            osmotic += p * product * exp(-y)
            positive_strength && (f += (mi / strength) * mj * p * gp)
        elseif kind === :c0
            c = p / (2sqrt(abs(_pitzer_charge(charges, i) * _pitzer_charge(charges, j))))
            gamma[i] += big_z * c * mj
            gamma[j] += big_z * c * mi
            csum += product * c
            osmotic += big_z * product * c
        elseif kind === :lambda
            # Neutral-species self-interactions λii carry half weight in the osmotic term.
            multiplicity = i == j ? 1 : 2
            gamma[i] += multiplicity * p * mj
            gamma[j] += multiplicity * p * mi
            osmotic += (multiplicity / 2) * p * product
        else # ψ or ζ
            l = parameter.species[3]
            ml = _pitzer_molality(m, l)
            gamma[i] += p * mj * ml
            gamma[j] += p * mi * ml
            gamma[l] += p * product
            osmotic += p * product * ml
        end
    end
    return f, csum, osmotic
end

function _pitzer_etheta_sums!(gamma, sys, m, aphi, strength, root)
    f = osmotic = zero(root + aphi)
    _primal_value(strength) > 0 || return f, osmotic
    scale = 6aphi * root
    charges = sys.species_charge
    @inbounds for pairs in (sys.etheta_pairs, sys.macinnes_virtual_etheta), (i, j) in pairs
        zi, zj = _pitzer_charge(charges, i), _pitzer_charge(charges, j)
        zz = zi * zj
        ji, qi = _pitzer_j(scale * zi^2)
        jj, qj = _pitzer_j(scale * zj^2)
        jij, qij = _pitzer_j(scale * zz)
        jdiff = zz * (jij - (ji + jj) / 2)
        qdiff = zz * (qij - (qi + qj) / 2)
        mi, mj = _pitzer_molality(m, i), _pitzer_molality(m, j)
        ri, rj = mi / strength, mj / strength
        gamma[i] += rj * jdiff / 2
        gamma[j] += ri * jdiff / 2
        f += ri * rj * (qdiff - 2jdiff) / 8
        osmotic += ri * mj * qdiff / 8
    end
    return f, osmotic
end

"""
    calc_pitzer_activity!(out, sys, molality, tc, patm, scratch) -> aw

Update Pitzer log10 γ in place and compute ionic strength and water activity directly from the solutes.
Parallel calls on the same compiled system require separate scratch space. At exactly zero ionic strength,
use a finite zero tangent. At nonzero ionic strength, include zero-concentration tracers in the composition Jacobian.
"""
function calc_pitzer_activity!(out::AbstractVector{T}, sys::CompiledSystem,
                               molality::AbstractVector{<:Real}, tc::Real, patm::Real,
                               scratch::PitzerScratch{T}) where {T<:Real}
    validate_tp(tc, patm)
    Base.require_one_based_indexing(out, molality)
    length(out) == length(molality) == nspecies(sys) ||
        throw(DimensionMismatch("Pitzer species array length mismatch"))
    cl = _pitzer_reference_chloride(sys)
    length(scratch.ln_gamma) == max(nspecies(sys), cl) ||
        throw(DimensionMismatch("Pitzer activity workspace size mismatch"))
    length(scratch.param_vals) == _pitzer_parameter_count(sys) ||
        throw(DimensionMismatch("Pitzer parameter workspace size mismatch"))
    gamma = scratch.ln_gamma
    fill!(gamma, zero(T))
    charges = sys.species_charge
    strength = big_z = sum_m = zero(T)
    @inbounds for i in sys.solutes
        mi, z = molality[i], charges[i]
        strength += 0.5 * z^2 * mi
        big_z += abs(z) * mi
        sum_m += mi
    end
    root = _primal_value(strength) > 0 ? sqrt(strength) : zero(strength)
    water = _water_debye(tc, patm)
    aphi = water.A * LN10 / 3
    d, d1, d2 = _pitzer_dilute_terms(aphi, root, water.tk, patm)
    f, csum, osmotic = _pitzer_parameter_sums!(gamma, scratch.param_vals, sys, molality,
                                               water.tk, strength, root, big_z)
    fe, os_e = _pitzer_etheta_sums!(gamma, sys, molality, aphi, strength, root)
    f += fe
    osmotic += os_e - aphi * root^3 / (1 + 1.2root)
    @inbounds for i in sys.solutes
        z = abs(charges[i])
        slope = z == 1 ? d1 : z == 2 ? d2 : d
        gamma[i] += z^2 * (slope + f) + z * csum
    end
    reference = sys.macinnes
    if reference !== nothing
        @inbounds begin
            cl > nspecies(sys) && (gamma[cl] += d1 + f + csum)
            shift = gamma[cl] - _pitzer_macinnes_reference(reference, d1, root, strength, water.tk)
            for i in sys.solutes
                gamma[i] += charges[i] * shift
            end
        end
    end
    @inbounds for i in 1:nspecies(sys)
        out[i] = gamma[i] / LN10
    end
    # Compute φ∑m = ∑m + 2 OSMOT directly to retain the water-activity tangent at infinite dilution.
    return convert(T, exp(-(sum_m + 2osmotic) / 55.50837))
end

function calc_pitzer_activity!(out::AbstractVector{T}, sys::CompiledSystem,
                               molality::AbstractVector{<:Real}, tc::Real,
                               patm::Real; scratch=PitzerScratch{T}(sys)) where {T<:Real}
    return calc_pitzer_activity!(out, sys, molality, tc, patm, scratch)
end

"""
    calc_activity!(out, sys, molality, I, tc, patm; pitzer_scratch=nothing) -> aw

Select the standard, LLNL B-dot, or Pitzer model from the compiled system. The Pitzer path recomputes I from molality.
"""
function calc_activity!(out::AbstractVector{T}, sys::CompiledSystem, molality::AbstractVector{<:Real},
                        I::Real, tc::Real, patm::Real; pitzer_scratch=nothing) where {T<:Real}
    if sys.pitzer_mode
        scratch = pitzer_scratch === nothing ? PitzerScratch{T}(sys) : pitzer_scratch
        return calc_pitzer_activity!(out, sys, molality, tc, patm, scratch)
    end
    aw = aqueous_water_activity(sys, molality)
    _calc_nonpitzer_activity!(out, sys, I, tc, patm)
    return convert(T, aw)
end
