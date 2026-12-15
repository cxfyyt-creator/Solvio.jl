# Water properties and volume conventions follow PHREEQC v3.8.6 utilities.cpp, prep.cpp, and read.cpp.
const LN10 = log(10.0)
const GFW_WATER = 0.018016
const AH2O_FACTOR = 0.017
const PHREEQC_AVOGADRO = 6.02252e23
const PHREEQC_R_KJ_MOL_K = 0.00831470
const R_ATM_CM3_MOL_K = 82.057
const T_REF_K = 298.15

_primal_value(x::Real) = x
_primal_value(x::ForwardDiff.Dual) = _primal_value(ForwardDiff.value(x))

"""Check the reservoir calculation domain. Supply temperature in °C and absolute pressure in atm."""
@inline function validate_tp(tc::Real, patm::Real)
    0 <= _primal_value(tc) <= 300 && 0 < _primal_value(patm) <= 1000 ||
        throw(DomainError((tc, patm), "valid range is 0–300 °C and 0 < P ≤ 1000 atm"))
    return nothing
end

@inline function _validate_tc(tc)
    0 <= _primal_value(tc) <= 300 ||
        throw(DomainError(tc, "valid temperature range is 0–300 °C"))
    return nothing
end

@inline function _kell_at_1atm(tc)
    # Kell (1975) correlation for liquid water at 1 atm. The polynomial returns kg/m³.
    p = evalpoly(tc, (999.83952, 16.945176, -7.9870401e-3,
                      -46.170461e-6, 105.56302e-9, -280.54253e-12))
    return 1e-3 * p / (1 + 16.879850e-3 * tc)
end

@inline function _wagner_pruss_saturation(tk)
    u = cbrt(1 - tk / 647.096)
    return 0.322 * (evalpoly(u, (1., 1.99274064, 1.09965342)) -
                    0.510839303 * u^5 - 1.75493479 * u^16 -
                    45.5170352 * u^43 - 6.7469445e5 * u^110)
end

@inline function _compression_fit(tc)
    return (
        evalpoly(tc, (5.188e-2, -4.1885519e-4, 6.6780748e-6, -3.6648699e-8, 8.3501912e-11)),
        evalpoly(tc, (-6.0251348e-6, 3.6696407e-7, -9.2056269e-9, 6.7024182e-11, -1.5947241e-13)),
        evalpoly(tc, (-2.2983596e-9, -4.0133819e-10, 1.2619821e-11, -9.8952363e-14, 2.3363281e-16)),
        evalpoly(tc, (7.0517647e-11, 6.8566831e-12, -2.2829750e-13, 1.8113313e-15, -4.2475324e-18)),
    )
end

@inline function _compression(dp, coefficients)
    p0, p1, p2, p3 = coefficients
    # ΔP³√|ΔP| extends the liquid-water branch below saturation while retaining a continuous derivative at saturation.
    root = iszero(_primal_value(dp)) ? zero(dp) : sqrt(abs(dp))
    change = dp * (p0 + dp * (p1 + dp * (p2 + p3 * root)))
    slope = p0 + dp * (2p1 + dp * (3p2 + 3.5p3 * root))
    return 1e-3 * change, 1e-3 * slope
end

@inline function _density_terms(tc, patm)
    tk = tc + 273.15
    saturation_pressure = exp(11.6702 - 3816.44 / (tk - 46.13))
    fit = _compression_fit(tc)
    change, slope = _compression(patm - saturation_pressure, fit)
    if _primal_value(tc) < 130
        reference_change, _ = _compression(1 - saturation_pressure, fit)
        kell_saturated = _kell_at_1atm(tc) - reference_change
        if _primal_value(tc) <= 90
            return kell_saturated + change, slope
        end
        # Blend the Kell correlation with the upstream high-temperature saturation formulation for pure water over 90–130 °C.
        u = (tc - 90) / 40
        weight = u^3 * (10 + u * (-15 + 6u))
        return kell_saturated + weight * (_wagner_pruss_saturation(tk) - kell_saturated) + change, slope
    end
    return _wagner_pruss_saturation(tk) + change, slope
end

@inline function _dielectric_terms(tc, patm)
    tk = tc + 273.15
    dielectric_1000 = 342.79 * exp(tk * (-5.0866e-3 + tk * 9.469e-7))
    c = -2.0525 + 3115.9 / (tk - 182.89)
    b = -8032.5 + 4214200 / tk + 2.1417 * tk
    denominator = b + 1.01325 * patm
    dielectric = dielectric_1000 + c * log(denominator / (b + 1000))
    return dielectric, c / denominator
end

"""Pure liquid-water density in g/cm³, extrapolated along the liquid branch below saturation pressure."""
@inline function water_density(tc::Real, patm::Real)
    validate_tp(tc, patm)
    return first(_density_terms(tc, patm))
end

"""Bradley–Pitzer relative permittivity of pure water."""
@inline function water_dielectric(tc::Real, patm::Real)
    validate_tp(tc, patm)
    return first(_dielectric_terms(tc, patm))
end

@inline function _water_debye(tc, patm)
    rho, rho_p = _density_terms(tc, patm)
    eps, eps_bar = _dielectric_terms(tc, patm)
    tk = tc + 273.15
    coupling = 1.671008e-3 / (eps * tk)
    inverse_length = sqrt(8π * PHREEQC_AVOGADRO * coupling * rho * 1e-3)
    A = inverse_length * coupling / (2LN10)
    B = inverse_length * 1e-8
    return (; rho, eps, A, B, rho_p, eps_bar, tk, coupling, inverse_length)
end

"""Pure-water density, relative permittivity, and molar-mass-scaled Debye–Hückel A and B parameters."""
@inline function debye_huckel_params(tc::Real, patm::Real)
    validate_tp(tc, patm)
    water = _water_debye(tc, patm)
    return (; water.rho, water.eps, water.A, water.B)
end

@inline _coefficient(coefficients, i, default=0.0) =
    i <= length(coefficients) ? @inbounds(coefficients[i]) : default

@inline function _temperature_logk(logk_25C, delta_h, coeffs, tk)
    if !isempty(coeffs) && any(!iszero, coeffs)
        return _coefficient(coeffs, 1) + _coefficient(coeffs, 2) * tk +
               _coefficient(coeffs, 3) / tk + _coefficient(coeffs, 4) * log10(tk) +
               _coefficient(coeffs, 5) / (tk * tk) + _coefficient(coeffs, 6) * tk * tk
    end
    return logk_25C - delta_h / (PHREEQC_R_KJ_MOL_K * LN10) * (inv(tk) - inv(T_REF_K))
end

"""Evaluate the analytical logK expression for an aqueous species or phase. Use the van't Hoff relation if the coefficients are absent or all zero."""
@inline function eval_analytic_logk(logk_25C::Real, delta_h::Real, coeffs, tc::Real)
    _validate_tc(tc)
    return _temperature_logk(logk_25C, delta_h, coeffs, tc + 273.15)
end

@inline _temperature_logk(expr::LogKExpression, tk) =
    _temperature_logk(expr.logk_25C, expr.delta_h, expr.analytic, tk)

function _parse_named_logk(name, body)
    logk = 0.0
    enthalpy = 0.0
    analytic = Float64[]
    for raw in eachsplit(body, '\n')
        fields = split(first(split(raw, '#'; limit=2, keepempty=true)))
        isempty(fields) && continue
        option = replace(lowercase(first(fields)), r"^-" => "")
        if option in ("log_k", "logk")
            length(fields) == 2 || throw(ArgumentError("log_k requires one value in named expression $name"))
            logk = parse(Float64, fields[2])
        elseif option in ("delta_h", "deltah")
            2 <= length(fields) <= 3 || throw(ArgumentError("invalid delta_h arguments in named expression $name"))
            unit = length(fields) == 3 ? fields[3] : "kJ"
            enthalpy = _enthalpy_in_kj(parse(Float64, fields[2]), unit, name)
        elseif option in ("analytic", "analytical_expression", "a_e", "ae")
            2 <= length(fields) <= 7 || throw(ArgumentError("invalid number of analytical coefficients in named expression $name"))
            analytic = parse.(Float64, fields[2:end])
        else
            throw(ArgumentError("unsupported option $(first(fields)) in named expression $name"))
        end
    end
    return LogKExpression(logk, enthalpy, analytic)
end

@inline function _volume_state(tc, patm, I)
    water = _water_debye(tc, patm)
    root = _primal_value(I) > 0 ? sqrt(I) : zero(I)
    born = 41.84004 * water.eps_bar / (water.eps * water.eps)
    epsilon_p_over_epsilon = 1.01325 * water.eps_bar / water.eps
    compressibility = water.rho_p / water.rho
    av = water.inverse_length * water.coupling * R_ATM_CM3_MOL_K * water.tk *
         (epsilon_p_over_epsilon - compressibility / 3)
    return (; water_volume=1000GFW_WATER / water.rho, pb=2600 + 1.01325 * patm,
             temp_shift=tc + 45.15, av, born, water.B, root, I)
end

@inline function _aqueous_volume(sys, i, state)
    neutral = zero(state.water_volume + state.I)
    i == 1 && return state.water_volume + neutral
    raw = @inbounds sys.vm[i]
    isempty(raw) && return neutral
    # The tabulated Vm coefficients use the SUPCRT convention. The first five terms use the original reader's unit conversions.
    v = neutral + 4.184004 * raw[1] + 4184.004 * _coefficient(raw, 2) / state.pb +
        (41.84004 * _coefficient(raw, 3) + 418400.4 * _coefficient(raw, 4) / state.pb) /
        state.temp_shift - 1e5 * _coefficient(raw, 5) * state.born
    z = @inbounds sys.species_charge[i]
    if !iszero(z) && _primal_value(state.I) > 0
        radius = _coefficient(raw, 6)
        slope = 0.5 * z^2 * state.av * state.root
        v += radius < 1e-5 ? slope : slope / (1 + radius * state.B * state.root)
        ci = _coefficient(raw, 7) + _coefficient(raw, 8) / state.temp_shift +
             _coefficient(raw, 9) * state.temp_shift
        v += ci * state.I^_coefficient(raw, 10, 1.0)
    end
    return v
end

"""
    calc_species_logk!(out, sys, tc, patm; I=zero(eltype(out)))

Update species reaction logK in place. The pressure correction is zero at and below 1 atm. At 1 atm, use the derivative on that branch.
Compiled basis rows have no mass-action equation.
"""
function calc_species_logk!(out::AbstractVector{T}, sys::CompiledSystem, tc::Real,
                            patm::Real; I::Real=zero(T)) where {T<:Real}
    validate_tp(tc, patm)
    Base.require_one_based_indexing(out)
    length(out) == nspecies(sys) || throw(DimensionMismatch("species logK output length mismatch"))
    tk = tc + 273.15
    @inbounds for i in 1:nspecies(sys)
        value = _temperature_logk(sys.logk_25C[i], sys.delta_h[i], sys.analytic_coeffs[i], tk)
        for term in sys.named_logk[i]
            value += term.coefficient * _temperature_logk(term.expression, tk)
        end
        out[i] = value
    end
    if _primal_value(patm) > 1 && !sys.llnl_mode
        state = _volume_state(tc, patm, I)
        factor = (patm - 1) / (LN10 * R_ATM_CM3_MOL_K * tk)
        @inbounds for i in (size(sys.master_dep, 2) + 1):nspecies(sys)
            volume = _aqueous_volume(sys, i, state)
            for k in sys.dep_offsets[i]:(sys.dep_offsets[i+1]-1)
                volume -= sys.dep_coeffs[k] * _aqueous_volume(sys, sys.dep_indices[k], state)
            end
            out[i] -= factor * sys.self_stoich[i] * volume
        end
    end
    return out
end

"""Update phase logK in place by accumulating reaction volumes from the CSR representation of net aqueous stoichiometry."""
function calc_phase_logk!(out::AbstractVector{T}, sys::CompiledSystem, tc::Real,
                          patm::Real; I::Real=zero(T)) where {T<:Real}
    validate_tp(tc, patm)
    Base.require_one_based_indexing(out)
    length(out) == nphases(sys) || throw(DimensionMismatch("phase logK output length mismatch"))
    tk = tc + 273.15
    @inbounds for i in 1:nphases(sys)
        out[i] = _temperature_logk(sys.phase_logk[i], tk)
    end
    if _primal_value(patm) > 1 && !sys.llnl_mode
        state = _volume_state(tc, patm, I)
        factor = (patm - 1) / (LN10 * R_ATM_CM3_MOL_K * tk)
        @inbounds for i in 1:nphases(sys)
            tc_gas, pc_gas, _ = sys.phase_pr[i]
            pr_gas = sys.gas_phases[i] && tc_gas > 0 && pc_gas > 0
            iszero(sys.phase_vm[i]) && !pr_gas && continue
            delta_volume = -sys.phase_vm[i] + zero(factor)
            for k in sys.phase_offsets[i]:(sys.phase_offsets[i+1]-1)
                delta_volume += sys.phase_coeffs[k] * _aqueous_volume(sys, sys.phase_indices[k], state)
            end
            out[i] -= factor * delta_volume
        end
    end
    return out
end
