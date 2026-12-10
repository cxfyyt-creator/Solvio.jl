"""FB Newton with monitored recovery, inventory/temperature continuation and exact phase cleanup."""
Base.@kwdef struct AdaptiveEquilibriumSolver <: AbstractEquilibriumSolver
    primary::LMANCPSolver = LMANCPSolver()
    collapse_steps::Int = 6
    collapse_alpha::Float64 = 1e-3
    min_progress::Float64 = 0.003
    reference_temperature::Float64 = 25.0
    temperature_stride::Float64 = 10.0
    continuation_budget::Int = 28
end

"""Optional caller-owned record. Each concurrent solve needs its own record."""
Base.@kwdef mutable struct AdaptiveDiagnostics
    path::Symbol = :not_run
    total_iterations::Int = 0
    attempts::Int = 0
    early_stops::Int = 0
    legacy_thermal_restarts::Int = 0
    continuation_steps::Int = 0
    rejected_substeps::Int = 0
    polished::Bool = false
end

_solver_workspace(::AdaptiveEquilibriumSolver,sys) = EquilibriumWorkspace(sys)
_retry_inherited(::AdaptiveEquilibriumSolver) = false

mutable struct _CollapseMonitor
    previous::Float64
    consecutive::Int
end

function _collapsed!(m, s, norm, last_step, logaw, external_guess)
    slow = last_step < s.collapse_alpha && norm >= (1-s.min_progress)*m.previous
    m.consecutive = slow ? m.consecutive+1 : 0
    m.previous = norm
    return !isfinite(norm) || (external_guess && logaw > log10(1.05)) ||
           m.consecutive >= s.collapse_steps
end

function _adaptive_trial(s,sys,p,x0,ws,info; monitor=true, legacy_thermal=true, external_guess=false)
    function attempt(system, problem, layout, initial, backend, workspace)
        watch = _CollapseMonitor(Inf,0)
        stop = monitor ? (_,n,a,w) -> _collapsed!(watch,s,n,a,w,external_guess) : nothing
        step = _newton_attempt(system,problem,layout,initial,backend,workspace;stop)
        info.attempts += 1
        info.total_iterations += step.iterations
        # The hash-locked primary solver still returns the legacy reason text.
        info.early_stops += step.reason == "\u81ea\u9002\u5e94\u65e9\u505c"
        return step
    end
    return _solve_equilibrium(s.primary,sys,p,x0,ws) do system,problem,layout,initial,backend,workspace,budget
        if legacy_thermal
            count_before = info.attempts
            step = _newton(system,problem,layout,initial,backend,workspace;restart_budget=budget,attempt)
            info.legacy_thermal_restarts += info.attempts > count_before+1
            return step
        end
        return attempt(system,problem,layout,initial,backend,workspace)
    end
end

function _adaptive_xlma(s,sys,p,x0,ws,info)
    work = _solver_workspace(s,sys)
    return _solve_equilibrium(s,sys,p,x0,ws) do system,problem,layout,initial,backend,_,budget
        function attempt(args...)
            step = _newton_attempt(args...)
            info.attempts += 1
            info.total_iterations += step.iterations
            return step
        end
        _newton(system,problem,layout,initial,backend,work;restart_budget=budget,attempt)
    end
end

# Account for only consecutive accepted substeps. Rejected predictors never
# mutate the previous physical iterate or the final target inventory.
function _adaptive_continue(make_problem,s,sys,seed,ws,info,initial_stride,synergy)
    lambda, stride = 0.0, initial_stride
    used_xlma = false
    for _ in 1:s.continuation_budget
        next = min(1.0,lambda+stride)
        p = make_problem(next)
        current = _adaptive_trial(s,sys,p,seed.x,ws,info;legacy_thermal=false)
        # The interior-point corrector is restricted to phase-branch motion on
        # a continued subproblem, with a valid previous physical state.
        if !current.converged && synergy && current.phase_switches > 1 &&
           any(p.phase_active_mask) && _water_activity_feasible(current.water_activity)
            backend = XLMASolver(;s.primary.max_iter,s.primary.tol,s.primary.ncp_scale,s.primary.pe_error_tol)
            current = _adaptive_xlma(backend,sys,p,seed.x,ws,info)
            used_xlma |= current.converged
        end
        if current.converged
            info.continuation_steps += 1
            seed, lambda = current, next
            lambda == 1.0 && return seed,used_xlma
            stride = min(1.0, current.iterations <= 12 ? 2stride : stride)
        else
            info.rejected_substeps += 1
            stride /= 2
            stride >= 1/4096 || break
        end
    end
    return nothing,used_xlma
end

function _adaptive_temperature(s,sys,p,ws,info)
    origin = s.reference_temperature
    distance = abs(p.tc-origin)
    distance > s.temperature_stride/2 || return nothing
    anchor = _rebuild_problem(sys,p;tc=origin)
    seed = _adaptive_trial(s,sys,anchor,nothing,ws,info;monitor=false,legacy_thermal=false)
    seed.converged || return nothing
    result,_ = _adaptive_continue(s,sys,seed,ws,info,min(1.0,s.temperature_stride/distance),false) do lambda
        lambda == 1.0 ? p : _rebuild_problem(sys,p;tc=origin+lambda*(p.tc-origin))
    end
    return result
end

function _adaptive_inventory(s, sys, p, ws, info)
    # Remove explicit phase stock before solving a well-posed aqueous anchor.
    # Its evaluated balances define the exact starting constraint manifold.
    stock = p.phase_start .* p.phase_active_mask
    b = max.(p.b_elements-sys.phase_elem*stock,0.)
    water = max(p.mass_water_prescribed,MIN_WATER_MASS)
    aq = _rebuild_problem(sys,p;b_elements=b,fixed_pH=true,fixed_water_mass=true,
                          mass_water_prescribed=water,freeze_pe=true,redox_supported=false,
                          phase_active_mask=falses(nphases(sys)),phase_start=zeros(nphases(sys)))
    seed = _adaptive_trial(s,sys,aq,nothing,ws,info;monitor=false,legacy_thermal=false)
    seed.converged || return nothing,false
    start_b = sys.elem_matrix*seed.moles
    start_o = dot(sys.species_o,seed.moles)
    start_q = dot(sys.species_q,seed.moles)
    start_charge = dot(sys.species_charge,seed.moles)
    offsets = [p.phase_active_mask[i] && !sys.gas_phases[i] ?
        max(0.,seed.phase_si[i]-p.si_targets[i]+0.25) : 0. for i in 1:nphases(sys)]
    return _adaptive_continue(s,sys,seed,ws,info,0.125,true) do lambda
        lambda == 1.0 && return p
        complement = 1-lambda
        return _rebuild_problem(sys,p;b_elements=complement.*start_b.+lambda.*p.b_elements,
            B_O=complement*start_o+lambda*p.B_O,B_H2O=complement*start_q+lambda*p.B_H2O,
            Q_target=complement*start_charge+lambda*p.Q_target,si_targets=p.si_inputs.+complement.*offsets,
            phase_start=lambda.*stock)
    end
end

function _adaptive_redox_gauge(s, sys, p, ws, info)
    sys.redox_mode === :free && !p.freeze_pe && !p.redox_supported || return nothing

    # Restart from the input pe when the free-pe search has no acceptable root.
    # A failed free-pe iterate can supply a gauge that makes its reduced solve ill-conditioned.
    pinned = _rebuild_problem(sys, p; freeze_pe=true)
    root = _adaptive_trial(s, sys, pinned, nothing, ws, info; monitor=false, legacy_thermal=false)
    root.converged || return nothing
    was_polished = info.polished
    root = _adaptive_polish(s, sys, root, ws, info)
    root === nothing && return nothing

    open = CoordinateLayout(sys, p; freeze_pe=false, ncp_scale=root.layout.ncp_scale, ncp=root.layout.ncp)
    if _reduced_hydrogen_polished(root.x, p, sys, open, ws)
        bound = _pe_error_bound(sys, p, open, root.x)
        if bound > s.primary.pe_error_tol
            step = (; x=root.x, success=true, infeasible=false, iterations=root.iterations,
                     norm=root.max_scaled_residual, reason="", last_step=root.last_step,
                     phase_switches=root.phase_switches)
            return _make_result(sys, p, root.layout, step, :unresolved;
                                seed=p.pe_prescribed, bound, workspace=ws)
        end
    end

    info.polished = was_polished
    return nothing
end

@inline function _needs_boundary_polish(r)
    for (p,i) in enumerate(r.layout.pp)
        if r.problem.phase_active_mask[p] && !iszero(r.x[i]) &&
           r.phase_si[p]-r.problem.si_targets[p] < -1e-8
            return true
        end
    end
    return false
end

function _adaptive_polish(s,sys,r,ws,info)
    _needs_boundary_polish(r) || return r
    p,l = r.problem,r.layout
    x = copy(r.x)
    released = [i for (j,i) in enumerate(l.pp) if p.phase_active_mask[j] &&
                r.phase_si[j]-p.si_targets[j] < -1e-8]
    x[released] .= 0.0
    residual = similar(x)
    J = zeros(length(x),length(x))
    cache = _constant_logk(sys,p)
    work = _with_thermo_cache(ws,cache)
    f!,config = _jacobian_workspace(sys,p,l,x,similar(x),cache)
    step_size = r.last_step
    for n in 0:3
        residual!(residual,x,p,sys,l,work)
        if _physical_check(residual,x,p,l,work) && _inventory_polished(residual,p,l)
            bound = r.pe_err_bound
            if r.pe_status === :identified
                bound = _pe_error_bound(sys,p,l,x)
                bound <= s.primary.pe_error_tol || return nothing
            elseif r.pe_status === :unresolved && p.redox_supported && !p.freeze_pe
                open = CoordinateLayout(sys,p;freeze_pe=false)
                _reduced_hydrogen_polished(x,p,sys,open,work) || return nothing
            end
            step = (;x,success=true,infeasible=false,iterations=r.iterations+n,norm=maximum(abs,residual),
                    reason="",last_step=step_size,phase_switches=r.phase_switches)
            polished = _make_result(sys,p,l,step,r.pe_status;seed=r.pe_guess,bound,input_pe=r.pe_input,workspace=work)
            _needs_boundary_polish(polished) && return nothing
            info.polished = true
            return polished
        end
        n == 3 && break
        ForwardDiff.jacobian!(J,f!,similar(residual),x,config,Val(false))
        for i in released
            fill!(view(J,i,:),0.0)
            J[i,i] = 1.0
            residual[i] = 0.0
        end
        factor = lu!(J;check=false)
        issuccess(factor) || return nothing
        direction = factor \ (-residual)
        step_size = _step_limit(direction,l)
        x .+= step_size .* direction
        x[released] .= 0.0
        info.total_iterations += 1
        _valid_coordinates(x,l) && _water_activity_feasible(_positive_power10(x[l.ah2o])) || return nothing
    end
    return nothing
end

function equilibrate(s::AdaptiveEquilibriumSolver,sys::CompiledSystem,p::ExtensiveProblem;
                     x0=nothing,ws::Union{Nothing,EquilibriumWorkspace{Float64}}=nothing,
                     diagnostics::Union{Nothing,AdaptiveDiagnostics}=nothing)
    s.primary.ncp === :fb && s.collapse_steps>0 && 0<s.collapse_alpha<1 && 0<s.min_progress<1 &&
        isfinite(s.reference_temperature) && isfinite(s.temperature_stride) &&
        s.temperature_stride>0 && s.continuation_budget>0 || throw(ArgumentError("invalid adaptive solver configuration"))
    work = ws===nothing ? _solver_workspace(s,sys) : ws
    info = diagnostics===nothing ? AdaptiveDiagnostics() : diagnostics
    info.path,info.total_iterations,info.attempts,info.early_stops = :failed,0,0,0
    info.legacy_thermal_restarts,info.continuation_steps,info.rejected_substeps,info.polished = 0,0,0,false
    nonfinite_seed = x0!==nothing && !all(isfinite,x0)
    if nonfinite_seed
        length(x0)==length(CoordinateLayout(sys,p)) || throw(DimensionMismatch("x0 coordinate length mismatch"))
    end
    initial = nonfinite_seed ? nothing : x0
    primary = _adaptive_trial(s,sys,p,initial,work,info;external_guess=initial!==nothing)
    if primary.converged
        result = _adaptive_polish(s,sys,primary,work,info)
        if result !== nothing
            info.path = nonfinite_seed ? :sanitized_cold :
                        info.legacy_thermal_restarts==0 ? :primary_fast : :primary_thermal
            return result
        end
    end
    if initial!==nothing && (!primary.infeasible || primary.infeasible_reason=="\u521d\u503c\u8d85\u51fa\u53ef\u884c\u57df")
        cold = _adaptive_trial(s,sys,p,nothing,work,info)
        if cold.converged
            result = _adaptive_polish(s,sys,cold,work,info)
            if result !== nothing
                info.path = :sanitized_cold
                return result
            end
        end
        primary = cold
    end
    primary.infeasible && return primary
    target = p isa ExtensiveProblem{Float64} ? p : primary.problem
    target = _rebuild_problem(sys,target;pe_prescribed=Float64(p.pe_prescribed),
                              freeze_pe=p.freeze_pe,redox_supported=p.redox_supported)
    from_temperature = _adaptive_temperature(s,sys,target,work,info)
    if from_temperature !== nothing
        result = _adaptive_polish(s,sys,from_temperature,work,info)
        if result !== nothing
            info.path = :homotopy_temp
            return result
        end
    end
    from_gauge = _adaptive_redox_gauge(s,sys,target,work,info)
    if from_gauge !== nothing
        info.path = :redox_gauge_recovery
        return from_gauge
    end
    from_inventory,used_xlma = _adaptive_inventory(s,sys,target,work,info)
    if from_inventory !== nothing
        result = _adaptive_polish(s,sys,from_inventory,work,info)
        if result !== nothing
            info.path = used_xlma ? :xlma_synergy : :homotopy_general
            return result
        end
    end
    if primary.converged
        step = (;x=primary.x,success=false,infeasible=false,iterations=primary.iterations,
                 norm=primary.max_scaled_residual,reason="depleted-phase cleanup failed physical verification",last_step=primary.last_step,
                 phase_switches=primary.phase_switches)
        return _make_result(sys,primary.problem,primary.layout,step,primary.pe_status;workspace=work)
    end
    return primary
end
