"""Perturbed primal–dual mass-action solver using the standard equilibrium coordinates."""
Base.@kwdef struct XLMASolver <: AbstractEquilibriumSolver
    max_iter::Int = 80
    tol::Float64 = 1e-11
    ncp_scale::Float64 = 1.0
    pe_error_tol::Float64 = 1e-4
    verbose::Bool = false
    tau_initial::Float64 = 1e-4
    tau_min::Float64 = 1e-15
    fraction::Float64 = 0.995
end

const _XLMA_DUAL = ForwardDiff.Dual{typeof(ForwardDiff.Tag(_EquilibriumJacobianTag(), Float64)),Float64,4}

struct _XLMAWorkspace
    system::CompiledSystem
    aqueous::EquilibriumWorkspace{Float64}
    dual::EquilibriumWorkspace{_XLMA_DUAL}
    jacobian::Matrix{Float64}
    balanced::Matrix{Float64}
    phase_gradient::Matrix{Float64}
    affinity::Vector{Float64}
    trial_affinity::Vector{Float64}
    residual::Vector{Float64}
    ad_residual::Vector{Float64}
    weights::Vector{Float64}
    scales::Vector{Float64}
    dx::Vector{Float64}
    trial::Vector{Float64}
    slack::Vector{Float64}
    trial_slack::Vector{Float64}
    ds::Vector{Float64}
    complement_weights::Vector{Float64}
    phase_scales::Vector{Float64}
end

function _solver_workspace(::XLMASolver, sys)
    n = nelements(sys) + (sys.redox_mode === :nonredox ? 4 : 5) + nphases(sys) +
        (sys.pitzer_mode ? length(sys.solutes) : 0)
    return _XLMAWorkspace(sys, EquilibriumWorkspace(sys), EquilibriumWorkspace(sys,_XLMA_DUAL),
                          zeros(n,n), zeros(n,n), zeros(nphases(sys),n), zeros(n), zeros(n), zeros(n), zeros(n),
                          ones(n), ones(n), zeros(n), zeros(n),
                          zeros(nphases(sys)), zeros(nphases(sys)), zeros(nphases(sys)),
                          ones(nphases(sys)), ones(nphases(sys)))
end

function _xlma_affinity!(r, x, prob, sys, layout, ws)
    state = evaluate_state!(ws, x, prob, sys, layout)
    return _residual_from_state!(r, x, prob, sys, layout, ws, state, true)
end

# Use the limiting conserved inventory as the amount scale; trace stocks
# would otherwise make the initial central-path product unattainable.
function _xlma_phase_scales!(scales, sys, prob, layout, active)
    for p in active
        stock = 1.0
        for e in layout.mb
            coefficient = sys.phase_elem[e,p]
            if coefficient > 0 && e != prob.charge_element_idx
                stock = min(stock,prob.b_elements[e]/coefficient)
            end
        end
        scales[p] = layout.ncp_scale/max(stock,1e-15)
    end
end

# Eliminate the slack step from the primal and complementarity equations.
# g = SI - target + s, c = (scale*n)*s - tau, ds = -g - dSI.
function _xlma_eliminate!(J, gradient, rhs, a, x, s, active, layout, phase_scales, tau)
    copyto!(rhs,a)
    for p in active
        i = layout.pp[p]
        scale = phase_scales[p]
        q = scale*x[i]
        for j in axes(J,2)
            gradient[p,j] = J[i,j]
            J[i,j] *= -q
        end
        J[i,i] += scale*s[p]
        rhs[i] = -q*a[i] - tau
    end
end

function _xlma_merit(a, x, s, weights, complement_weights, active, layout, phase_scales, tau)
    merit, norm = 0.0, 0.0
    for i in eachindex(a)
        u = weights[i]*a[i]
        merit += u^2
        norm = max(norm,abs(u))
    end
    for p in active
        i = layout.pp[p]
        q = phase_scales[p]*x[i]
        g = a[i]+s[p]
        c = complement_weights[p]*(q*s[p]-tau)
        merit += g^2+c^2
        norm = max(norm,abs(g),abs(c))
    end
    return merit, norm
end

function _xlma_search!(w, x, prob, sys, layout, ws, active, tau, fraction, merit)
    alpha_primal, alpha_dual = _step_limit(w.dx,layout), 1.0
    for p in active
        i = layout.pp[p]
        w.dx[i] < 0 && (alpha_primal = min(alpha_primal, -fraction*x[i]/w.dx[i]))
        w.ds[p] < 0 && (alpha_dual = min(alpha_dual, -fraction*w.slack[p]/w.ds[p]))
    end
    alpha = min(alpha_primal,alpha_dual)
    for _ in 1:30
        @. w.trial = x + alpha*w.dx
        @. w.trial_slack = w.slack + alpha*w.ds
        if _valid_coordinates(w.trial,layout) && w.trial[layout.ah2o] <= log10(1.05) &&
           all(p -> w.trial[layout.pp[p]] > 0 && w.trial_slack[p] > 0, active)
            _xlma_affinity!(w.trial_affinity,w.trial,prob,sys,layout,ws)
            value, _ = _xlma_merit(w.trial_affinity,w.trial,w.trial_slack,w.weights,w.complement_weights,active,layout,w.phase_scales,tau)
            if isfinite(value) && value < merit*(1-1e-4*alpha) &&
               all(i -> ws.log10_m[i] < 45,sys.solutes)
                copyto!(x,w.trial)
                copyto!(w.slack,w.trial_slack)
                copyto!(w.affinity,w.trial_affinity)
                return alpha
            end
        end
        alpha *= 0.5
    end
    return NaN
end

# After reaching the barrier floor, solve the exact local phase equations.
# Released phases have an identity row and are set to zero exactly.
function _xlma_polish!(x, prob, sys, layout, w, ws, active, differentiate!, budget)
    released = [p for p in active if w.phase_scales[p]*x[layout.pp[p]] < w.slack[p]]
    for p in released
        x[layout.pp[p]] = 0.0
    end
    last_step = NaN
    for iteration in 0:min(4,budget)
        residual!(w.residual,x,prob,sys,layout,ws)
        if _physical_check(w.residual,x,prob,layout,ws) && _inventory_polished(w.residual,prob,layout) &&
           maximum(abs,w.residual) <= 1e-12
            return true, iteration, maximum(abs,w.residual), last_step
        end
        iteration == min(4,budget) && break
        differentiate!()
        copyto!(w.residual,w.ad_residual)
        for p in released
            i = layout.pp[p]
            fill!(view(w.jacobian,i,:),0.0)
            w.jacobian[i,i] = 1.0
            w.residual[i] = x[i]
        end
        _balance_jacobian!(w.balanced,w.weights,w.scales,w.jacobian)
        jac = lu!(w.balanced;check=false)
        issuccess(jac) || return false, iteration, Inf, last_step
        @. w.dx = -w.weights*w.residual
        ldiv!(jac,w.dx)
        w.dx .*= w.scales
        alpha = _step_limit(w.dx,layout)
        @. w.trial = x + alpha*w.dx
        for p in released
            w.trial[layout.pp[p]] = 0.0
        end
        _valid_coordinates(w.trial,layout) || return false, iteration, Inf, last_step
        _water_activity_feasible(_positive_power10(w.trial[layout.ah2o])) ||
            return false, iteration, Inf, last_step
        copyto!(x,w.trial)
        last_step = alpha
    end
    return false, min(4,budget), maximum(abs,w.residual), last_step
end

function _newton_attempt(sys, prob, layout, initial, solver::XLMASolver, w::_XLMAWorkspace)
    active = findall(prob.phase_active_mask)
    if isempty(active)
        aqueous = LMANCPSolver(; solver.max_iter, solver.tol, solver.ncp_scale, solver.pe_error_tol, solver.verbose)
        return _newton_attempt(sys,prob,layout,initial,aqueous,w.aqueous)
    end
    cache = _constant_logk(sys,prob)
    ws = _with_thermo_cache(w.aqueous,cache)
    dual = _with_thermo_cache(w.dual,cache)
    x = initial === nothing ? _initial_coordinates(sys,prob,layout,ws) : Float64.(initial)
    _set_fixed_coordinates!(x,prob,layout)
    last_step = NaN
    if !_valid_coordinates(x,layout)
        return (; x, success=false, infeasible=x[layout.mh2o]<log10(MIN_WATER_MASS),
                iterations=0, norm=Inf, reason="initial guess outside the feasible domain", last_step)
    end
    if initial !== nothing
        residual!(w.residual,x,prob,sys,layout,ws)
        norm = maximum(abs,w.residual)
        if norm <= solver.tol && _physical_check(w.residual,x,prob,layout,ws) &&
           _inventory_polished(w.residual,prob,layout)
            return (; x, success=true, infeasible=false, iterations=0, norm, reason="", last_step)
        end
    end
    tau = solver.tau_initial
    _xlma_phase_scales!(w.phase_scales,sys,prob,layout,active)
    _xlma_affinity!(w.affinity,x,prob,sys,layout,ws)
    fill!(w.slack,0.0)
    fill!(w.ds,0.0)
    for p in active
        i = layout.pp[p]
        s = max(-w.affinity[i],sqrt(tau))
        w.slack[p] = s
        x[i] = max(x[i],tau/(w.phase_scales[p]*s))
    end
    _xlma_affinity!(w.affinity,x,prob,sys,layout,ws)
    phase_branch = falses(length(layout.pp))
    _phase_switches!(phase_branch,x,ws.phase_si,prob,layout)
    phase_switches = 0
    f!(out,z) = _xlma_affinity!(out,z,prob,sys,layout,dual)
    tag = ForwardDiff.Tag(_EquilibriumJacobianTag(),Float64)
    config = ForwardDiff.JacobianConfig(f!,w.ad_residual,x,ForwardDiff.Chunk{4}(),tag)
    differentiate!() = ForwardDiff.jacobian!(w.jacobian,f!,w.ad_residual,x,config,Val(false))
    norm = Inf
    for iteration in 0:solver.max_iter
        differentiate!()
        all(isfinite,w.jacobian) || return (; x, success=false, infeasible=false, iterations=iteration,
                                             norm=Inf, reason="nonfinite interior-point Jacobian", last_step, phase_switches)
        _xlma_eliminate!(w.jacobian,w.phase_gradient,w.residual,w.affinity,x,w.slack,active,layout,w.phase_scales,tau)
        _balance_jacobian!(w.balanced,w.weights,w.scales,w.jacobian)
        if layout.mh != 0 && !layout.fixed[layout.mh]
            mh = layout.mh
            if iteration == 0 && maximum(abs,view(w.balanced,:,mh)) < 1e-7 &&
               abs(w.affinity[mh]) <= _inventory_accuracy(prob.B_H2O)
                return (; x, success=false, infeasible=false, iterations=0, norm=maximum(abs,w.affinity),
                        reason="initial pe is unobservable", last_step, pe_unobservable=true)
            end
            for e in layout.mb
                if iszero(prob.b_elements[e]) && iszero(w.affinity[e]) &&
                   all(iszero,view(w.balanced,e,:)) && all(iszero,view(w.balanced,:,e))
                    w.balanced[e,e] = 1.0
                end
            end
        end
        # The search checks both original KKT rows. The compressed rows are used
        # only for the linear solve and must not be counted a second time.
        @. w.dx = -w.weights*w.residual
        for p in active
            i = layout.pp[p]
            w.weights[i] = 0.0
            w.complement_weights[p] = inv(max(w.phase_scales[p]*x[i]+w.slack[p],1e-12))
        end
        merit, norm = _xlma_merit(w.affinity,x,w.slack,w.weights,w.complement_weights,active,layout,w.phase_scales,tau)
        if norm <= max(solver.tol,0.15*tau^0.75)
            if tau == solver.tau_min
                success, extra, norm, polish_step = _xlma_polish!(
                    x,prob,sys,layout,w,ws,active,differentiate!,solver.max_iter-iteration)
                return (; x, success, infeasible=false, iterations=iteration+extra, norm,
                        reason=success ? "" : "interior-point final state failed pure-phase and conservation checks", phase_switches,
                        last_step=isfinite(polish_step) ? polish_step : last_step)
            end
            gap = sum(p -> w.phase_scales[p]*x[layout.pp[p]]*w.slack[p],active)/length(active)
            tau = max(solver.tau_min,min(0.2*tau,gap^1.5))
            _xlma_eliminate_rhs!(w.dx,w.jacobian,w.affinity,x,active,layout,w.phase_scales,tau)
            merit, norm = _xlma_merit(w.affinity,x,w.slack,w.weights,w.complement_weights,active,layout,w.phase_scales,tau)
        end
        iteration == solver.max_iter && break
        solver.verbose && @info "xLMA" iteration norm tau
        jac = lu!(w.balanced;check=false)
        issuccess(jac) || return (; x, success=false, infeasible=false, iterations=iteration,
                                   norm, reason="singular interior-point Jacobian", last_step, phase_switches)
        # Recover ds with the original affinity derivatives, before elimination.
        ldiv!(jac,w.dx)
        w.dx .*= w.scales
        for p in active
            i = layout.pp[p]
            w.ds[p] = -w.affinity[i]-w.slack[p]-dot(view(w.phase_gradient,p,:),w.dx)
        end
        accepted = _xlma_search!(w,x,prob,sys,layout,ws,active,tau,solver.fraction,merit)
        isfinite(accepted) || return (; x, success=false, infeasible=false, iterations=iteration,
                                       norm, reason="interior-point line search failed to decrease residual", last_step, phase_switches)
        last_step = accepted
        phase_switches += _phase_switches!(phase_branch,x,ws.phase_si,prob,layout)
    end
    return (; x, success=false, infeasible=false, iterations=solver.max_iter, norm,
            reason="maximum interior-point iterations exceeded", last_step, phase_switches)
end

function _xlma_eliminate_rhs!(rhs,J,a,x,active,layout,phase_scales,tau)
    for p in active
        i = layout.pp[p]
        weight = inv(max(maximum(abs,view(J,i,:)),1e-12))
        rhs[i] = weight*(phase_scales[p]*x[i]*a[i]+tau)
    end
end

function equilibrate(solver::XLMASolver, sys::CompiledSystem, input::ExtensiveProblem;
                     x0=nothing, ws::Union{Nothing,_XLMAWorkspace}=nothing)
    0 < solver.tau_min <= min(1e-14,solver.tau_initial) && isfinite(solver.tau_initial) &&
        0 < solver.fraction < 1 || throw(ArgumentError("invalid interior-point barrier parameters or step fraction"))
    work = ws === nothing ? _solver_workspace(solver,sys) : ws
    work.system === sys || throw(ArgumentError("interior-point workspace does not match compiled topology"))
    return _solve_equilibrium(solver,sys,input,x0,work.aqueous) do system, problem, layout, initial, backend, _, restart_budget
        _newton(system,problem,layout,initial,backend,work;restart_budget)
    end
end
