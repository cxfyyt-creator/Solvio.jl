"""Ordering of external sensitivity parameters. For gas phases, the input SI parameter is the base-10 log of partial pressure."""
struct SensitivityParamMap
    system::CompiledSystem
    names::Vector{Symbol}
    b_elements::UnitRange{Int}
    B_O::Int
    B_H2O::Int
    Q_target::Int
    si_targets::UnitRange{Int}
    include_si_targets::Bool
end

function SensitivityParamMap(sys::CompiledSystem; include_Q_target::Bool=false, include_si_targets::Bool=false)
    n = nelements(sys)
    fields = vcat([:tc, :patm], [Symbol("b_", k) for k in sys.elements], [:B_O, :B_H2O])
    charge = include_Q_target ? n + 5 : 0
    include_Q_target && push!(fields, :Q_target)
    first_phase = length(fields) + 1
    include_si_targets && append!(fields, [Symbol("si_", k) for k in sys.phase_names])
    return SensitivityParamMap(sys,fields, 3:(2+n), 3+n, 4+n, charge,
                               first_phase:length(fields), include_si_targets)
end

Base.length(map::SensitivityParamMap) = length(map.names)

"""Return the one-based parameter index, or `nothing` when the parameter is absent."""
param_index(map::SensitivityParamMap, name::Symbol) = findfirst(==(name), map.names)

"""Physical branch, reduced free-pe status, and one-norm condition estimate of the equilibrated Jacobian."""
struct DifferentiabilityCertificate
    status::Symbol
    smooth::Bool
    redox_degraded::Bool
    pe_status::Symbol
    pe_error_bound::Float64
    cond_Fx::Float64
    phase_status::Vector{Symbol}
    phase_margins::Vector{Tuple{Float64,Float64}}
end

"""Snapshot of state and observable derivatives with respect to external parameters."""
struct SensitivityResult
    certificate::DifferentiabilityCertificate
    param_map::SensitivityParamMap
    dx_du::Matrix{Float64}
    dW_du::Vector{Float64}
    dpH_du::Vector{Float64}
    dI_du::Vector{Float64}
    daw_du::Vector{Float64}
    dpe_du::Vector{Float64}
    dmolality_du::Matrix{Float64}
    dmoles_du::Matrix{Float64}
    dphase_moles_du::Matrix{Float64}
    dphase_si_du::Matrix{Float64}
end

struct _LocalSensitivityTag end

"""Task-local scratch space for local AD, equilibration, and accumulation of observables."""
struct SensitivityWorkspace{D,C}
    system::CompiledSystem
    param_map::SensitivityParamMap
    Fx::Matrix{Float64}
    Fu::Matrix{Float64}
    dx_du::Matrix{Float64}
    inputs::Vector{Float64}
    output::Vector{Float64}
    jacobian::Matrix{Float64}
    config::C
    equilibrium::EquilibriumWorkspace{D}
    dual_b::Vector{D}
    dual_si_inputs::Vector{D}
    dual_si_targets::Vector{D}
    dual_phase_start::Vector{D}
    active::Vector{Int}
    scaled::Matrix{Float64}
    rhs::Matrix{Float64}
    colscale::Vector{Float64}
    dy_du::Matrix{Float64}
end

function SensitivityWorkspace(sys::CompiledSystem, layout::CoordinateLayout, map::SensitivityParamMap)
    map.system === sys || throw(ArgumentError("parameter map does not match the compiled system"))
    n, u, s, p = length(layout), length(map), nspecies(sys), nphases(sys)
    ny = 4 + 2s + 2p
    inputs, output = zeros(n+u), zeros(n+ny)
    tag = ForwardDiff.Tag(_LocalSensitivityTag(), Float64)
    D = ForwardDiff.Dual{typeof(tag),Float64,4}
    cfg = ForwardDiff.JacobianConfig(nothing, output, inputs, ForwardDiff.Chunk{4}(), tag)
    return SensitivityWorkspace(sys, map, zeros(n,n), zeros(n,u), zeros(n,u), inputs, output,
                                zeros(n+ny,n+u), cfg, EquilibriumWorkspace(sys,D),
                                zeros(D,nelements(sys)), zeros(D,p), zeros(D,p), zeros(D,p),
                                zeros(Int,n), zeros(n,n), zeros(n,u), ones(n), zeros(ny,u))
end

function _pack_sensitivity_parameters!(u, prob, map)
    u[1], u[2] = prob.tc, prob.patm
    copyto!(u, first(map.b_elements), prob.b_elements, 1, length(prob.b_elements))
    u[map.B_O], u[map.B_H2O] = prob.B_O, prob.B_H2O
    iszero(map.Q_target) || (u[map.Q_target] = prob.Q_target)
    if map.include_si_targets
        copyto!(u, first(map.si_targets), prob.si_inputs, 1, length(prob.si_inputs))
    end
    return u
end

function _dual_sensitivity_problem!(ws::SensitivityWorkspace{D}, prob, u) where D
    map, sys = ws.param_map, ws.system
    copyto!(ws.dual_b, 1, u, first(map.b_elements), length(ws.dual_b))
    tc, patm = u[1], u[2]
    @inbounds for i in 1:nphases(sys)
        raw = map.include_si_targets ? u[map.si_targets[i]] : prob.si_inputs[i]
        ws.dual_si_inputs[i] = raw
        ws.dual_si_targets[i] = gas_equilibrium_si_target(sys, i, raw, tc)
        ws.dual_phase_start[i] = prob.phase_start[i]
    end
    target_charge = iszero(map.Q_target) ? prob.Q_target : u[map.Q_target]
    return ExtensiveProblem{D}(tc, patm, ws.dual_b, u[map.B_O], u[map.B_H2O], target_charge,
                               ws.dual_si_targets, ws.dual_si_inputs, prob.fixed_pH, prob.pH_prescribed,
                               prob.charge_element_idx, prob.fixed_water_mass, prob.mass_water_prescribed,
                               prob.pe_prescribed, prob.phase_active_mask, ws.dual_phase_start,
                               prob.redox_supported, prob.freeze_pe, sys)
end

function _local_sensitivity!(out, z, ws, res)
    sys, layout = ws.system, res.layout
    n, s, p = length(layout), nspecies(sys), nphases(sys)
    x = view(z, 1:n)
    u = view(z, n+1:length(z))
    prob = _dual_sensitivity_problem!(ws, res.problem, u)
    eq = ws.equilibrium
    state = evaluate_state!(eq, x, prob, sys, layout)
    _residual_from_state!(view(out,1:n), x, prob, sys, layout, eq, state)
    @inbounds begin
        out[n+1], out[n+2], out[n+3], out[n+4] = state.water, -x[layout.cb], state.strength, state.aw
        start = n + 4
        for i in 1:s
            out[start+i] = eq.molality[i]
            out[start+s+i] = state.water * eq.molality[i]
        end
        start += 2s
        for i in 1:p
            out[start+i] = prob.phase_active_mask[i] ? x[layout.pp[i]] : zero(eltype(x))
            out[start+p+i] = eq.phase_si[i]
        end
    end
    return out
end

function _sensitivity_phases(sys, res, deg_rel_tol, deg_si_tol, act_tol)
    prob = res.problem
    status = Vector{Symbol}(undef,nphases(sys))
    margins = Vector{Tuple{Float64,Float64}}(undef,nphases(sys))
    for p in 1:nphases(sys)
        reference = Inf
        for i in 1:nelements(sys)
            iszero(sys.phase_elem[i,p]) || (reference = min(reference,abs(prob.b_elements[i])))
        end
        isinf(reference) && (reference = abs(prob.B_O))
        relative = res.x[res.layout.pp[p]] / max(reference,1e-6)
        slack = prob.si_targets[p] - res.phase_si[p]
        margins[p] = (relative,slack)
        status[p] = if !isfinite(relative) || !isfinite(slack)
            :unclassified
        elseif !prob.phase_active_mask[p]
            :inactive
        elseif abs(relative) <= deg_rel_tol && abs(slack) <= deg_si_tol
            :degenerate_boundary
        elseif relative > deg_rel_tol && abs(slack) <= act_tol
            :active
        elseif abs(relative) <= act_tol && slack > deg_si_tol
            :inactive
        else
            :unclassified
        end
    end
    return status, margins
end

function _certificate(res, status, condition, phases, margins)
    return DifferentiabilityCertificate(status, status in (:smooth,:reduced_smooth),
                                        res.pe_status === :unresolved, res.pe_status,
                                        res.pe_err_bound, condition, phases, margins)
end

function _unavailable_sensitivity(sys, res, map, cert)
    u = length(map)
    s, p = nspecies(sys), nphases(sys)
    return SensitivityResult(cert, map, fill(NaN,length(res.layout),u),
                             fill(NaN,u), fill(NaN,u), fill(NaN,u), fill(NaN,u), fill(NaN,u),
                             fill(NaN,s,u), fill(NaN,s,u), fill(NaN,p,u), fill(NaN,p,u))
end

function _scaled_sensitivity_solve!(ws, excluded, cond_tol)
    n, u = size(ws.Fu)
    indices = ws.active
    kept = 0
    for j in 1:n
        j == excluded && continue
        kept += 1
        indices[kept] = j
    end
    A = view(ws.scaled, 1:kept, 1:kept)
    rhs = view(ws.rhs, 1:kept, :)
    @inbounds for i in 1:kept
        row = indices[i]
        largest = 0.0
        for j in 1:kept
            largest = max(largest,abs(ws.Fx[row,indices[j]]))
        end
        largest > 0 || return Inf
        for j in 1:kept
            A[i,j] = ws.Fx[row,indices[j]] / largest
        end
        for j in 1:u
            rhs[i,j] = -ws.Fu[row,j] / largest
        end
    end
    anorm = 0.0
    @inbounds for j in 1:kept
        largest = maximum(abs,view(A,:,j))
        largest > 0 || return Inf
        ws.colscale[j] = inv(largest)
        column_sum = 0.0
        for i in 1:kept
            A[i,j] /= largest
            column_sum += abs(A[i,j])
        end
        anorm = max(anorm,column_sum)
    end
    all(isfinite,rhs) || return Inf
    factor = lu!(A; check=false)
    issuccess(factor) || return Inf
    condition = inv(LinearAlgebra.LAPACK.gecon!('1',factor.factors,anorm))
    isfinite(condition) && condition <= cond_tol || return condition
    ldiv!(factor,rhs)
    fill!(ws.dx_du,0.)
    @inbounds for j in 1:u, i in 1:kept
        ws.dx_du[indices[i],j] = ws.colscale[i] * rhs[i,j]
    end
    return all(isfinite,ws.dx_du) ? condition : Inf
end

"""
    implicit_sensitivity(sys, res; ws=nothing, deg_rel_tol=1e-7, deg_si_tol=1e-7,
                         act_tol=1e-7, cond_tol=1e12, include_Q_target=false,
                         include_si_targets=false)

Differentiate along the converged physical branch. When pe is unidentifiable, retain the gauge used by the solve and return NaN for pe derivatives.
At a pressure kink, use the low-pressure branch of the thermodynamic interface. Any workspace must match the requested parameter options.
"""
function implicit_sensitivity(sys::CompiledSystem, res::EquilibriumResult;
                              ws=nothing, deg_rel_tol::Float64=1e-7, deg_si_tol::Float64=1e-7,
                              act_tol::Float64=1e-7, cond_tol::Float64=1e12,
                              include_Q_target::Bool=false, include_si_targets::Bool=false)
    sys === res.system || throw(ArgumentError("equilibrium result does not match the system used for sensitivity analysis"))
    all(t -> isfinite(t) && t > 0, (deg_rel_tol,deg_si_tol,act_tol,cond_tol)) ||
        throw(ArgumentError("sensitivity certificate thresholds must be finite and positive"))
    map = ws === nothing ? SensitivityParamMap(sys; include_Q_target, include_si_targets) : ws.param_map
    n, u = length(res.layout), length(map)
    if ws !== nothing
        ws.system === sys && size(ws.Fu) == (n,u) &&
            (!iszero(map.Q_target)) == include_Q_target && map.include_si_targets == include_si_targets ||
            throw(ArgumentError("sensitivity workspace does not match the system or parameter options"))
    end
    if !res.converged || res.infeasible || !_water_activity_feasible(res.water_activity) ||
       !_water_activity_feasible(_positive_power10(res.x[res.layout.ah2o]))
        cert = _certificate(res,:not_converged,Inf,fill(:unclassified,nphases(sys)),
                            fill((NaN,NaN),nphases(sys)))
        return _unavailable_sensitivity(sys,res,map,cert)
    end
    phases, margins = _sensitivity_phases(sys,res,deg_rel_tol,deg_si_tol,act_tol)
    if :degenerate_boundary in phases
        cert = _certificate(res,:degenerate_boundary,Inf,phases,margins)
        return _unavailable_sensitivity(sys,res,map,cert)
    end
    excluded = res.pe_status === :unresolved ? res.layout.mh : 0
    invalid_gauge = res.pe_status === :unresolved && (excluded == 0 || !res.layout.fixed[excluded])
    if :unclassified in phases || invalid_gauge
        cert = _certificate(res,:ill_conditioned,Inf,phases,margins)
        return _unavailable_sensitivity(sys,res,map,cert)
    end

    work = ws === nothing ? SensitivityWorkspace(sys,res.layout,map) : ws
    copyto!(work.inputs,1,res.x,1,n)
    _pack_sensitivity_parameters!(view(work.inputs,n+1:n+u),res.problem,map)
    local!(out,source) = _local_sensitivity!(out,source,work,res)
    ForwardDiff.jacobian!(work.jacobian,local!,work.output,work.inputs,work.config,Val(false))
    if !all(isfinite,work.jacobian)
        cert = _certificate(res,:ill_conditioned,Inf,phases,margins)
        return _unavailable_sensitivity(sys,res,map,cert)
    end
    @views copyto!(work.Fx,work.jacobian[1:n,1:n])
    @views copyto!(work.Fu,work.jacobian[1:n,n+1:n+u])
    condition = _scaled_sensitivity_solve!(work,excluded,cond_tol)
    if !isfinite(condition) || condition > cond_tol
        cert = _certificate(res,:ill_conditioned,condition,phases,margins)
        return _unavailable_sensitivity(sys,res,map,cert)
    end
    @views copyto!(work.dy_du,work.jacobian[n+1:end,n+1:n+u])
    @views mul!(work.dy_du,work.jacobian[n+1:end,1:n],work.dx_du,1.,1.)
    if !all(isfinite,work.dy_du)
        cert = _certificate(res,:ill_conditioned,condition,phases,margins)
        return _unavailable_sensitivity(sys,res,map,cert)
    end

    status = iszero(excluded) ? :smooth : :reduced_smooth
    cert = _certificate(res,status,condition,phases,margins)
    pe = if res.pe_status === :identified
        -work.dx_du[res.layout.mh,:]
    elseif res.pe_status === :prescribed
        zeros(u)
    else
        fill(NaN,u)
    end
    s, p, dy = nspecies(sys), nphases(sys), work.dy_du
    return SensitivityResult(cert,map,copy(work.dx_du),dy[1,:],dy[2,:],dy[3,:],dy[4,:],pe,
                             dy[5:4+s,:],dy[5+s:4+2s,:],dy[5+2s:4+2s+p,:],dy[5+2s+p:4+2s+2p,:])
end

"""Return derivatives of absolute mole amounts and aqueous observables for reactive transport coupling."""
function coupled_extensive_sensitivities(sen::SensitivityResult)
    return (; sen.dmoles_du, sen.dphase_moles_du, sen.dW_du, sen.dpH_du,
            sen.certificate, sen.param_map)
end

"""Compute local sensitivities in chunks. Each task owns and reuses its AD workspace."""
function batch_sensitivity(sys::CompiledSystem, results::AbstractVector{EquilibriumResult};
                           threaded::Bool=true, ntasks::Int=Threads.nthreads(),
                           include_Q_target::Bool=false, include_si_targets::Bool=false, kwargs...)
    Base.require_one_based_indexing(results)
    output = Vector{SensitivityResult}(undef,length(results))
    map = SensitivityParamMap(sys; include_Q_target, include_si_targets)
    _run_equilibrium_chunks(length(results),threaded,ntasks) do interval
        work = SensitivityWorkspace(sys,results[first(interval)].layout,map)
        for i in interval
            output[i] = implicit_sensitivity(sys,results[i]; ws=work, include_Q_target, include_si_targets, kwargs...)
        end
    end
    return output
end
