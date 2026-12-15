# Shared by the primary solver and adaptive recovery.
const _INVALID_INITIAL_STATE = "initial guess outside the feasible domain"
const _ADAPTIVE_EARLY_STOP = "adaptive early stop"

"""Common equilibrium solver interface. All algorithms use `CompiledSystem` and `ExtensiveProblem`."""
abstract type AbstractEquilibriumSolver end

"""Configuration of the semismooth Newton LMA–NCP solver with physical acceptance checks and damped backtracking."""
struct LMANCPSolver <: AbstractEquilibriumSolver
    max_iter::Int
    tol::Float64
    ncp_scale::Float64
    pe_error_tol::Float64
    verbose::Bool
    ncp::Symbol
    function LMANCPSolver(max_iter, tol, ncp_scale, pe_error_tol, verbose, ncp::Symbol)
        ncp in (:fb, :min) || throw(ArgumentError("NCP must be :fb or :min"))
        return new(max_iter, tol, ncp_scale, pe_error_tol, verbose, ncp)
    end
end

LMANCPSolver(max_iter, tol, ncp_scale, pe_error_tol, verbose) =
    LMANCPSolver(max_iter, tol, ncp_scale, pe_error_tol, verbose, :fb)
LMANCPSolver(; max_iter=80, tol=1e-11, ncp_scale=1.0, pe_error_tol=1e-4, verbose=false, ncp=:fb) =
    LMANCPSolver(max_iter, tol, ncp_scale, pe_error_tol, verbose, ncp)
LMANCPSolver(ncp::Symbol; options...) = LMANCPSolver(; ncp, options...)

_solver_ncp(::AbstractEquilibriumSolver) = :fb
_solver_ncp(solver::LMANCPSolver) = solver.ncp

"""Equilibrium snapshot retaining the original coordinates for conservation diagnostics and local differentiation."""
struct EquilibriumResult
    converged::Bool
    infeasible::Bool
    infeasible_reason::String
    iterations::Int
    max_scaled_residual::Float64
    layout::CoordinateLayout
    x::Vector{Float64}
    problem::ExtensiveProblem{Float64}
    mass_water::Float64
    pH::Float64
    ionic_strength::Float64
    water_activity::Float64
    pe_status::Symbol
    pe_input::Union{Float64,Nothing}
    pe_guess::Union{Float64,Nothing}
    pe_final::Union{Float64,Nothing}
    pe_err_bound::Float64
    molality::Vector{Float64}
    moles::Vector{Float64}
    phase_moles::Vector{Float64}
    phase_si::Vector{Float64}
    phase_status::Vector{Symbol}
    system::CompiledSystem
    last_step::Float64
    phase_switches::Int
end

EquilibriumResult(args::Vararg{Any,23}) = EquilibriumResult(args..., NaN, 0)

function _rebuild_problem(sys, prob; tc=prob.tc, patm=prob.patm, b_elements=prob.b_elements,
                          B_O=prob.B_O, B_H2O=prob.B_H2O, Q_target=prob.Q_target,
                          si_targets=prob.si_inputs, fixed_pH=prob.fixed_pH, pH_prescribed=prob.pH_prescribed,
                          charge_element_idx=prob.charge_element_idx, fixed_water_mass=prob.fixed_water_mass,
                          mass_water_prescribed=prob.mass_water_prescribed, pe_prescribed=prob.pe_prescribed,
                          phase_active_mask=prob.phase_active_mask, phase_start=prob.phase_start,
                          redox_supported=prob.redox_supported, freeze_pe=prob.freeze_pe)
    prob.system === sys || throw(ArgumentError("extensive inventory does not match the compiled system"))
    return ExtensiveProblem(sys; tc, patm, b_elements, B_O, B_H2O, Q_target, si_targets,
                            fixed_pH, pH_prescribed, charge_element_idx, fixed_water_mass,
                            mass_water_prescribed, pe_prescribed, phase_active_mask,
                            phase_start, redox_supported, freeze_pe)
end

@inline function _mb_aqueous(sys, ws, row)
    result = 0.0
    @inbounds for i in 1:nspecies(sys)
        result += sys.elem_matrix[row, i] * ws.molality[i]
    end
    return result
end

function _initial_coordinates(sys, prob, layout, ws)
    x = zeros(length(layout))
    W = prob.mass_water_prescribed
    nspecial = layout.mh == 0 ? 2 : 3
    x[layout.cb] = -prob.pH_prescribed
    x[layout.mh2o] = log10(W)
    layout.mh == 0 || (x[layout.mh] = -prob.pe_prescribed)
    aqueous_seeds = zeros(length(layout.mb))
    for p in 1:nphases(sys)
        x[layout.pp[p]] = prob.phase_active_mask[p] ? prob.phase_start[p] : 0.0
    end
    strength = 1e-7
    for i in layout.mb
        remaining = prob.b_elements[i]
        for p in 1:nphases(sys)
            remaining -= sys.phase_elem[i, p] * x[layout.pp[p]]
        end
        seed = remaining / W
        if seed <= 1e-14 && prob.b_elements[i] > 0
            seed = min(0.012, 0.5prob.b_elements[i]/W)
        end
        aqueous_seeds[i] = max(seed, 0.0)
        master_amount = sys.elem_matrix[i, nspecial+i]
        c = max(aqueous_seeds[i]/master_amount, 1e-75)
        x[i] = log10(c)
        strength += 0.5 * sys.species_charge[nspecial+i]^2 * c
    end
    x[layout.mu] = min(strength, 10.0)
    x[layout.ah2o] = log10(max(0.01, 1 - AH2O_FACTOR * sum(aqueous_seeds)))
    # Equilibrate the aqueous speciation first at fixed water mass, pH, and pe to avoid large initial values for weak master species.
    for _ in 1:6
        state = evaluate_state!(ws, x, prob, sys, layout)
        for i in layout.mb
            available = aqueous_seeds[i]
            current = _mb_aqueous(sys, ws, i)
            if available > 0 && current > 0
                x[i] += clamp(log10(available/current), -8, 3)
            end
            if sys.pitzer_mode
                # Update master-species activity and γ together so the initial m=a/γ does not jump when γ changes.
                basis = nspecial + i
                x[i] += clamp(ws.pitzer_lg_calc[basis], -5, 5) - ws.log10_gamma[basis]
            end
        end
        if sys.pitzer_mode
            for (j, i) in enumerate(sys.solutes)
                x[layout.lg[j]] = clamp(ws.pitzer_lg_calc[i], -5, 5)
            end
        end
        actual_i = sum(i -> 0.5*sys.species_charge[i]^2*ws.molality[i], sys.solutes)
        x[layout.mu] = clamp(actual_i, 1e-12, 10.)
        x[layout.ah2o] = log10(clamp(state.aw_calc, 0.01, 1.0))
    end
    return x
end

@inline function _valid_coordinates(x, layout)
    return all(isfinite, x) && x[layout.mu] > 0 && x[layout.mh2o] >= log10(MIN_WATER_MASS) &&
           -15 < x[layout.ah2o] < 3
end

# Center the estimated aqueous pools in log space so extra valence states
# cannot make the initial mass estimate depend on the molality clamp.
function _center_aqueous_seed!(x, targets, prob, sys, layout, ws)
    corrections = similar(targets)
    for _ in 1:12
        state = evaluate_state!(ws, x, prob, sys, layout)
        for e in layout.mb
            corrections[e] = 0.0
            targets[e] > 0 || continue
            top = -Inf
            for i in sys.solutes
                n = sys.elem_matrix[e,i]
                n > 0 && (top = max(top, ws.log10_a[i] - ws.log10_gamma[i] + log10(n)))
            end
            total, slope = 0.0, 0.0
            for i in sys.solutes
                n = sys.elem_matrix[e,i]
                n > 0 || continue
                share = exp10(ws.log10_a[i] - ws.log10_gamma[i] + log10(n) - top)
                total += share
                slope += share * sys.master_dep[i, e+3]
            end
            if slope > 0 && total > 0
                delta = log10(targets[e]) - top - log10(total)
                corrections[e] = clamp(delta * total / slope, -60., 12.)
            end
        end
        @views x[layout.mb] .+= corrections
        _seed_activity_coordinates!(x, sys, layout, ws, state)
        maximum(abs, corrections; init=0.) < 1e-4 && break
    end
    return x
end

function _seed_activity_coordinates!(x, sys, layout, ws, state)
    actual_i = sum(i -> 0.5sys.species_charge[i]^2 * ws.molality[i], sys.solutes)
    x[layout.mu] = clamp(actual_i, 1e-12, 20.)
    x[layout.ah2o] = log10(clamp(state.aw_calc, 0.01, 1.0))
    if sys.pitzer_mode
        for (j, i) in enumerate(sys.solutes)
            x[layout.lg[j]] = clamp(ws.pitzer_lg_calc[i], -5., 5.)
        end
    end
    return nothing
end

function _phase_seed_projection(sys, prob, layout)
    stocked = findall(p -> prob.phase_active_mask[p] && prob.phase_start[p] > 0, eachindex(layout.pp))
    derivatives = zeros(length(stocked), length(layout.mb))
    for (row, p) in pairs(stocked), e in layout.mb
        for j in sys.phase_offsets[p]:(sys.phase_offsets[p+1]-1)
            derivatives[row,e] += sys.phase_coeffs[j] * sys.master_dep[sys.phase_indices[j], e+3]
        end
    end
    return stocked, pinv(derivatives)
end

function _joint_starting_points(sys, prob, layout, initial; allow_short=true)
    ws = EquilibriumWorkspace(sys; thermo_cache=_constant_logk(sys, prob))
    reference = _initial_coordinates(sys, prob, layout, ws)
    if !prob.fixed_water_mass
        solid_o = _phase_dot(sys.phase_o, reference, prob, layout.pp)
        water = (prob.B_O - solid_o)*GFW_WATER
        water >= MIN_WATER_MASS && (reference[layout.mh2o] = log10(water))
    end
    W = exp10(reference[layout.mh2o])
    targets = zeros(length(layout.mb))
    for e in layout.mb
        solid = _phase_dot(view(sys.phase_elem,e,:), reference, prob, layout.pp)
        aqueous = max(prob.b_elements[e] - solid, 0.)
        targets[e] = max(aqueous, min(0.001W, 0.01solid)) / W
        reference[e] = log10(max(targets[e] / sys.elem_matrix[e,e+3], 1e-75))
    end
    r = zeros(length(reference))
    function score(x)
        residual!(r, x, prob, sys, layout, ws)
        maximum(i -> ws.log10_a[i] - ws.log10_gamma[i], sys.solutes) > 2 && return Inf
        water = exp10(x[layout.mh2o])
        solutes = max(water * sum(targets), 1e-6)
        value = max(abs(r[layout.mh])/solutes, abs(r[layout.cb])/solutes,
                    abs(r[layout.mu]), abs(r[layout.ah2o]),
                    abs(r[layout.mh2o])/max(prob.B_O, 1e-6))
        for e in layout.mb
            value = max(value, abs(r[e]) / max(water*targets[e], 1e-10))
        end
        return max(value, maximum(abs, view(r, layout.pp); init=0.))
    end
    ranked = Tuple{Float64,Vector{Float64}}[]
    function add_candidate(x)
        value = score(x)
        isfinite(value) && push!(ranked, (value, x))
        return value
    end
    if initial !== nothing
        user = Float64.(initial)
        _set_fixed_coordinates!(user, prob, layout)
        _valid_coordinates(user, layout) && add_candidate(user)
        if allow_short && !isempty(ranked) && first(ranked)[1] < 1e-3 &&
           abs(r[layout.mh]) <= _row_tolerance(layout.mh, exp10(user[layout.mh2o]), prob, layout)
            return ranked, false
        end
    end
    _center_aqueous_seed!(reference, targets, prob, sys, layout, ws)
    first_score = add_candidate(reference)
    if allow_short && first_score <= 1e-3 && abs(r[layout.mh]) <= _row_tolerance(layout.mh, W, prob, layout)
        return sort!(ranked; by=first), false
    end
    stocked, projection = _phase_seed_projection(sys, prob, layout)
    pe_candidates = unique(vcat(-reference[layout.mh], collect(-10.:2.:18.)))
    ph_offsets = isempty(stocked) || prob.fixed_pH ? (0.,) : (0., -1., 1.)
    refine_aqueous = prob.fixed_pH && prob.fixed_water_mass && isempty(stocked)
    samples = Tuple{Float64,Float64,Vector{Float64}}[]
    for dpH in ph_offsets, pe in pe_candidates
        candidate = copy(reference)
        candidate[layout.cb] -= dpH
        candidate[layout.mh] = -pe
        _center_aqueous_seed!(candidate, targets, prob, sys, layout, ws)
        value = add_candidate(candidate)
        if refine_aqueous && isfinite(value)
            push!(samples, (pe, r[layout.mh], candidate))
        end
        isempty(stocked) && continue
        projected = copy(candidate)
        evaluate_state!(ws, projected, prob, sys, layout)
        @views projected[layout.mb] .+= projection * (prob.si_targets[stocked] - ws.phase_si[stocked])
        for _ in 1:3
            state = evaluate_state!(ws, projected, prob, sys, layout)
            _seed_activity_coordinates!(projected, sys, layout, ws, state)
        end
        add_candidate(projected)
    end
    # At prescribed pH and water mass, a sign change in the calibrated
    # aqueous hydrogen balance brackets a joint seed even at trace inventory.
    sort!(samples; by=first)
    for i in 2:length(samples)
        a, fa, lower = samples[i-1]
        b, fb, _ = samples[i]
        signbit(fa) == signbit(fb) && continue
        midpoint = copy(lower)
        for _ in 1:30
            pe = (a + b)/2
            midpoint[layout.mh] = -pe
            _center_aqueous_seed!(midpoint, targets, prob, sys, layout, ws)
            isfinite(score(midpoint)) || break
            fm = r[layout.mh]
            abs(fm) <= 1e-15 && break
            if signbit(fm) == signbit(fa)
                a, fa = pe, fm
            else
                b = pe
            end
        end
        add_candidate(midpoint)
    end
    isempty(ranked) && push!(ranked, (Inf, reference))
    return sort!(ranked; by=first), true
end

function _set_fixed_coordinates!(x, prob, layout)
    prob.fixed_pH && (x[layout.cb] = -prob.pH_prescribed)
    prob.fixed_water_mass && (x[layout.mh2o] = log10(prob.mass_water_prescribed))
    layout.mh != 0 && layout.fixed[layout.mh] && (x[layout.mh] = -prob.pe_prescribed)
    for (p, i) in enumerate(layout.pp)
        prob.phase_active_mask[p] || (x[i] = 0.0)
    end
    return x
end

struct _EquilibriumJacobianTag end

function _constant_logk(sys, prob)
    prob.patm > 1 && return nothing
    species, phases = zeros(nspecies(sys)), zeros(nphases(sys))
    calc_species_logk!(species, sys, prob.tc, prob.patm)
    calc_phase_logk!(phases, sys, prob.tc, prob.patm)
    return _EquilibriumThermoCache(prob.tc, prob.patm, species, phases)
end

function _jacobian_workspace(sys, prob, layout, x, r, cache=nothing)
    chunk = ForwardDiff.Chunk{4}()
    tag = ForwardDiff.Tag(_EquilibriumJacobianTag(), Float64)
    workspace = EquilibriumWorkspace(sys, ForwardDiff.Dual{typeof(tag),Float64,4}; thermo_cache=cache)
    f!(out, input) = residual!(out, input, prob, sys, layout, workspace)
    config = ForwardDiff.JacobianConfig(f!, r, x, chunk, tag)
    return f!, config
end

function _balance_jacobian!(A, weights, scales, J)
    for i in axes(J, 1)
        row_max = maximum(abs, view(J, i, :))
        weights[i] = inv(max(row_max, 1e-12))
        for j in axes(J, 2)
            A[i, j] = weights[i] * J[i, j]
        end
    end
    for j in axes(J, 2)
        largest = maximum(abs, view(A, :, j))
        scales[j] = inv(max(largest, 0.01))
        for i in axes(J, 1)
            A[i, j] *= scales[j]
        end
    end
    return nothing
end

function _step_limit(dx, layout)
    scale = 1.0
    for i in eachindex(dx)
        limit = if i == layout.mh && !layout.fixed[i]
            2.5
        elseif i == layout.cb || i == layout.mh
            2.
        elseif i == layout.mh2o
            0.25
        elseif i == layout.ah2o
            0.30
        elseif i in layout.lg
            1.0
        elseif i in layout.mb
            4.
        else
            Inf
        end
        abs(dx[i]) > limit && (scale = min(scale, limit/abs(dx[i])))
    end
    return scale
end

# Count changes in the amount-versus-undersaturation branch of each phase.
function _phase_switches!(previous, x, si, prob, layout)
    changes = 0
    for (p,i) in enumerate(layout.pp)
        active = prob.phase_active_mask[p] && layout.phase_scales[p]*x[i] > prob.si_targets[p]-si[p]
        changes += previous[p] != active
        previous[p] = active
    end
    return changes
end

function _line_search!(x, r, trial, trial_r, dx, weights, prob, sys, layout, ws, merit, last_step)
    step = _step_limit(dx, layout)
    for _ in 1:30
        @. trial = x + step*dx
        if _valid_coordinates(trial, layout) && (!sys.pitzer_mode || trial[layout.ah2o] <= log10(1.05))
            residual!(trial_r, trial, prob, sys, layout, ws)
            value = 0.0
            for j in eachindex(r)
                value += (weights[j]*trial_r[j])^2
            end
            finite_state = all(i -> ws.log10_m[i] < 45, sys.solutes)
            if finite_state && isfinite(value) && value < merit*(1 - 1e-4*step)
                copyto!(x, trial)
                copyto!(r, trial_r)
                last_step[] = step
                return true
            end
        end
        step *= 0.5
    end
    return false
end

function _with_thermo_cache(ws::EquilibriumWorkspace, cache)
    ws.thermo_cache === cache && return ws
    return EquilibriumWorkspace(ws.species_logk, ws.log10_gamma, ws.log10_a, ws.log10_m,
                                ws.molality, ws.phase_logk, ws.phase_si, ws.pitzer_scratch,
                                ws.pitzer_lg_calc, cache)
end

# Solve material rows to an absolute accuracy close to roundoff, even if
# Jacobian scaling makes those rows look small ahead of the other equations.
@inline _inventory_accuracy(target) = max(2e-13, 16eps(max(abs(target), 1.)))

function _inventory_polished(r, prob, layout)
    for e in layout.mb
        target = e == layout.charge_element_idx ? prob.Q_target : prob.b_elements[e]
        abs(r[e]) <= _inventory_accuracy(target) || return false
    end
    if !layout.fixed[layout.cb] && abs(r[layout.cb]) > _inventory_accuracy(prob.Q_target)
        return false
    end
    if !layout.fixed[layout.mh2o] && abs(r[layout.mh2o]) > _inventory_accuracy(prob.B_O)
        return false
    end
    return layout.mh == 0 || layout.fixed[layout.mh] ||
           abs(r[layout.mh]) <= _inventory_accuracy(prob.B_H2O)
end

function _reduced_hydrogen_polished(x, prob, sys, open, workspace)
    ws = workspace === nothing ? EquilibriumWorkspace(sys) : workspace
    state = evaluate_state!(ws, x, prob, sys, open)
    defect = state.water * _aq_dot(sys.species_q, ws.molality) +
             _phase_dot(sys.phase_q, x, prob, open.pp) - prob.B_H2O
    return abs(defect) <= _inventory_accuracy(prob.B_H2O)
end

function _newton_attempt(sys, prob, layout, initial, solver::LMANCPSolver, workspace; stop=nothing)
    cache = _constant_logk(sys, prob)
    ws = workspace === nothing ? EquilibriumWorkspace(sys; thermo_cache=cache) :
         _with_thermo_cache(workspace, cache)
    x = initial === nothing ? _initial_coordinates(sys, prob, layout, ws) : Float64.(initial)
    length(x) == length(layout) || throw(DimensionMismatch("x0 coordinate length mismatch"))
    _set_fixed_coordinates!(x, prob, layout)
    if !_valid_coordinates(x, layout)
        return (; x, success=false, infeasible=x[layout.mh2o] < log10(MIN_WATER_MASS),
                iterations=0, norm=Inf, reason=_INVALID_INITIAL_STATE)
    end
    n = length(x)
    J, A = zeros(n, n), zeros(n, n)
    r, work_r, trial_r, trial = zeros(n), zeros(n), zeros(n), zeros(n)
    weights, scales = ones(n), ones(n)
    f!, config = _jacobian_workspace(sys, prob, layout, x, work_r, cache)
    residual!(r, x, prob, sys, layout, ws)
    norm_r = Inf
    last_step = Ref(NaN)
    phase_branch = falses(length(layout.pp))
    _phase_switches!(phase_branch,x,ws.phase_si,prob,layout)
    phase_switches = 0
    for iteration in 0:solver.max_iter
        ForwardDiff.jacobian!(J, f!, work_r, x, config, Val(false))
        all(isfinite, J) || return (; x, success=false, infeasible=false, iterations=iteration,
                                    norm=Inf, reason="nonfinite residual Jacobian", last_step=last_step[], phase_switches)
        _balance_jacobian!(A, weights, scales, J)
        if layout.mh != 0 && !layout.fixed[layout.mh]
            mh = layout.mh
            if iteration == 0 && maximum(abs, view(A,:,mh)) < 1e-7 &&
               abs(r[mh]) <= _inventory_accuracy(prob.B_H2O)
                return (; x, success=false, infeasible=false, iterations=0,
                         norm=maximum(abs, r), reason="initial pe is unobservable", pe_unobservable=true)
            end
            # Anchor the increment of a structurally absent element only.
            for e in layout.mb
                if iszero(prob.b_elements[e]) && iszero(r[e]) &&
                   all(iszero, view(A,e,:)) && all(iszero, view(A,:,e))
                    A[e,e] = 1.
                end
            end
        end
        rhs = weights .* r
        norm_r = maximum(abs, rhs)
        accepted = _physical_check(r, x, prob, layout, ws) && _inventory_polished(r, prob, layout)
        if norm_r <= solver.tol
            if !_water_activity_feasible(_positive_power10(x[layout.ah2o]))
                return (; x, success=false, infeasible=false, iterations=iteration, norm=norm_r, last_step=last_step[], phase_switches,
                         reason="water activity outside feasible thermodynamic domain")
            elseif accepted
                return (; x, success=true, infeasible=false, iterations=iteration, norm=norm_r, last_step=last_step[], phase_switches, reason="")
            end
        end
        if stop !== nothing && stop(iteration,norm_r,last_step[],x[layout.ah2o])
            return (; x, success=false, infeasible=false, iterations=iteration, norm=norm_r,
                    last_step=last_step[], phase_switches, reason=_ADAPTIVE_EARLY_STOP)
        end
        iteration == solver.max_iter && break
        solver.verbose && @info "LMA–NCP" iteration norm_r
        merit = sum(abs2, rhs)
        jac = lu(A; check=false)
        moved = false
        if issuccess(jac)
            dx = scales .* (jac \ (-rhs))
            all(isfinite, dx) && (moved = _line_search!(x, r, trial, trial_r, dx, weights,
                                                       prob, sys, layout, ws, merit, last_step))
        end
        if !moved
            # Solve the damped least-squares problem directly in balanced coordinates
            # so that a singular direction does not get squared in normal equations.
            augmented = [A; zeros(n,n)]
            target = [-rhs; zeros(n)]
            for damping in (1e-12, 1e-9, 1e-6, 1e-3, 0.1, 1.0)
                for i in 1:n
                    augmented[n+i,i] = sqrt(damping)
                end
                dx = scales .* (augmented \ target)
                if all(isfinite, dx) && _line_search!(x, r, trial, trial_r, dx, weights,
                                                      prob, sys, layout, ws, merit, last_step)
                    moved = true
                    break
                end
            end
        end
        if !moved
            # Failed trials alter scratch space. Restore the state at the current coordinates before checking it.
            residual!(r, x, prob, sys, layout, ws)
            success = _physical_check(r, x, prob, layout, ws) && _inventory_polished(r, prob, layout) &&
                      maximum(abs, r) <= 1e-12
            return (; x, success, infeasible=false, iterations=iteration, norm=norm_r, last_step=last_step[], phase_switches,
                    reason=success ? "" : "line search failed to decrease residual")
        end
        phase_switches += _phase_switches!(phase_branch,x,ws.phase_si,prob,layout)
    end
    return (; x, success=false, infeasible=false, iterations=solver.max_iter,
            norm=norm_r, last_step=last_step[], phase_switches, reason="maximum iterations exceeded")
end

function _newton(sys, prob, layout, initial, solver, workspace=nothing;
                 restart_budget=nothing, attempt=nothing)
    solve_at(p, x0) = attempt === nothing ? _newton_attempt(sys,p,layout,x0,solver,workspace) :
                      attempt(sys,p,layout,x0,solver,workspace)
    step = solve_at(prob,initial)
    if step.success || step.infeasible || !sys.pitzer_mode || prob.tc <= 0 ||
       _water_activity_feasible(_positive_power10(step.x[layout.ah2o])) ||
       (restart_budget !== nothing && !restart_budget[])
        return step
    end
    restart_budget !== nothing && (restart_budget[] = false)
    # Keep every inventory and boundary condition except temperature.
    # A cooler liquid equilibrium supplies a physically admissible phase seed.
    anchor = _rebuild_problem(sys, prob; tc=max(0.0, prob.tc - 50.0))
    seed = solve_at(anchor,nothing)
    seed.success || return step
    return solve_at(prob,seed.x)
end

function _pe_error_bound(sys, prob, layout, x)
    n, mh = length(x), layout.mh
    scratch, J = zeros(n), zeros(n, n)
    f!, config = _jacobian_workspace(sys, prob, layout, x, scratch)
    ForwardDiff.jacobian!(J, f!, scratch, x, config, Val(false))
    rows = [i for i in 1:n if i != mh]
    block = J[rows, rows]
    rscale = [inv(max(maximum(abs, view(block, i, :)), 1e-12)) for i in axes(block, 1)]
    colscale = [inv(max(maximum(abs, view(block, :, j).*rscale), 1e-12)) for j in axes(block, 2)]
    scaled = (rscale .* block) .* transpose(colscale)
    target = colscale .* J[mh, rows]
    adjoint = pinv(scaled'; rtol=1e-10) * target
    # The Schur complement cannot certify pe if an unconstrained direction in the other coordinates affects H−2O.
    norm(scaled' * adjoint - target, Inf) <= 1e-8 * max(norm(target, Inf), eps()) || return Inf
    weights = rscale .* adjoint
    schur = abs(J[mh, mh] - dot(weights, J[rows, mh]))
    # Withhold certification if the pe column is indistinguishable within the scaled row space of the other constraints.
    isfinite(schur) && schur > 32eps(Float64)*max(1., abs(J[mh,mh])) || return Inf
    W = _positive_power10(x[layout.mh2o])
    # Use the equilibrium phase inventory in the residual scale. The
    # starting phase amounts can be changed without changing the equations.
    active_stock = x[layout.pp] .* prob.phase_active_mask
    function envelope_for(row)
        stock = 0.0
        target = 0.0
        if row == mh
            stock = dot(sys.phase_q, active_stock)
            target = prob.B_H2O
        elseif row == layout.mh2o && !layout.fixed[row]
            stock = dot(sys.phase_o, active_stock)
            target = prob.B_O
        elseif row in layout.mb && row != layout.charge_element_idx
            stock = dot(view(sys.phase_elem,row,:), active_stock)
            target = prob.b_elements[row]
        end
        iszero(stock) && return _row_tolerance(row, W, prob, layout)
        rounding = 16eps(max(abs(target), abs(stock), 1.0))
        return max(_balance_tolerance(target - stock, W), abs(scratch[row]) + rounding)
    end
    any(!iszero, active_stock) && residual!(scratch, x, prob, sys, layout, EquilibriumWorkspace(sys))
    envelope = envelope_for(mh)
    for (j, row) in enumerate(rows)
        envelope += abs(weights[j]) * envelope_for(row)
    end
    return envelope / schur
end

function _make_result(sys, prob, layout, step, status; seed=nothing, bound=Inf,
                      input_pe=status === :not_applicable ? nothing : prob.pe_prescribed,
                      workspace=nothing)
    x = step.x
    xusable = _valid_coordinates(x, layout)
    ws = workspace === nothing ? EquilibriumWorkspace(sys) : _with_thermo_cache(workspace, nothing)
    if xusable
        state = evaluate_state!(ws, x, prob, sys, layout)
        W, aw, strength = state.water, state.aw, state.strength
    else
        W, aw, strength = prob.mass_water_prescribed, NaN, NaN
        fill!(ws.molality, 0.0)
        fill!(ws.phase_si, NaN)
    end
    amounts = [prob.phase_active_mask[p] ? x[layout.pp[p]] : 0.0 for p in 1:nphases(sys)]
    pstatus = [if !prob.phase_active_mask[p]
                   :inactive
               elseif amounts[p] > _BALANCE_ATOL
                   :active
               elseif abs(ws.phase_si[p]-prob.si_targets[p]) <= _SI_ATOL
                   :degenerate
               else
                   :inactive
               end for p in 1:nphases(sys)]
    for p in eachindex(amounts)
        pstatus[p] !== :active && -1e-13 < amounts[p] < 0 && (amounts[p] = 0.)
    end
    pe_final = status === :prescribed ? prob.pe_prescribed : status === :identified ? -x[layout.mh] : nothing
    # Batch calls can reuse the scratch space because the result owns a separate numerical snapshot.
    molality = workspace === nothing ? ws.molality : copy(ws.molality)
    phase_si = workspace === nothing ? ws.phase_si : copy(ws.phase_si)
    return EquilibriumResult(step.success, step.infeasible, step.reason, step.iterations,
                             step.norm, layout, x, prob, W, -x[layout.cb], strength, aw,
                             status, input_pe, seed, pe_final, bound, molality,
                             W .* molality, amounts, phase_si, pstatus, sys, get(step, :last_step, NaN),
                             get(step, :phase_switches, 0))
end

"""Solve an extensive equilibrium problem. Different algorithms share this interface."""
function equilibrate(sys::CompiledSystem, prob::ExtensiveProblem; x0=nothing, solver=LMANCPSolver(),
                     ws=nothing, diagnostics=nothing)
    if diagnostics !== nothing
        return equilibrate(solver, sys, prob; x0, ws, diagnostics)
    end
    return ws === nothing ? equilibrate(solver, sys, prob; x0) : equilibrate(solver, sys, prob; x0, ws)
end

function _solve_equilibrium(stepper, solver, sys, input, x0, ws)
    if ws !== nothing
        length(ws.molality) == nspecies(sys) && length(ws.phase_si) == nphases(sys) &&
            (ws.pitzer_scratch !== nothing) == sys.pitzer_mode ||
            throw(DimensionMismatch("equilibrium workspace does not match the compiled system"))
    end
    solver.max_iter >= 0 && isfinite(solver.tol) && solver.tol > 0 &&
        isfinite(solver.pe_error_tol) && solver.pe_error_tol > 0 ||
        throw(ArgumentError("invalid solver iteration limit or tolerance"))
    prob = input isa ExtensiveProblem{Float64} ? input :
           _rebuild_problem(sys, input; tc=Float64(input.tc), patm=Float64(input.patm),
               b_elements=Float64.(input.b_elements), B_O=Float64(input.B_O), B_H2O=Float64(input.B_H2O),
               Q_target=Float64(input.Q_target), si_targets=Float64.(input.si_inputs),
               pH_prescribed=Float64(input.pH_prescribed), mass_water_prescribed=Float64(input.mass_water_prescribed),
               pe_prescribed=Float64(input.pe_prescribed), phase_start=Float64.(input.phase_start))
    layout = CoordinateLayout(sys, prob; freeze_pe=true, ncp_scale=solver.ncp_scale, ncp=_solver_ncp(solver))
    mode = sys.redox_mode
    fallback = mode === :fixed ? :prescribed : mode === :free ? :unresolved : :not_applicable
    invalid_water = !isfinite(prob.mass_water_prescribed) || prob.mass_water_prescribed < MIN_WATER_MASS ||
                    !isfinite(prob.B_O) || prob.B_O < 0 ||
                    (!prob.fixed_water_mass && prob.B_O*GFW_WATER < MIN_WATER_MASS)
    if invalid_water || any(b -> !isfinite(b) || b < 0, prob.b_elements)
        x = zeros(length(layout))
        x[layout.cb] = -prob.pH_prescribed
        step = (; x, success=false, infeasible=true, iterations=0, norm=Inf,
                reason=invalid_water ? "water mass or oxygen inventory outside feasible domain" : "element inventories must be finite and nonnegative")
        return _make_result(sys, prob, layout, step, fallback; workspace=ws)
    end
    x0 === nothing || length(x0) == length(layout) || throw(DimensionMismatch("x0 coordinate length mismatch"))
    if mode !== :free || prob.freeze_pe
        step = stepper(sys, prob, layout, x0, solver, ws, nothing)
        return _make_result(sys, prob, layout, step, fallback;
                            seed=mode === :free ? prob.pe_prescribed : nothing, workspace=ws)
    end

    guess = x0 === nothing ? prob.pe_prescribed : -Float64(x0[layout.mh])
    open = CoordinateLayout(sys, prob; freeze_pe=false, ncp_scale=solver.ncp_scale, ncp=_solver_ncp(solver))
    tried = Vector{Float64}[]
    reduced = Tuple{Float64,NamedTuple}[]
    best = nothing
    restart_budget = sys.pitzer_mode ? Ref(true) : nothing
    for allow_short in (true, false)
        ranked, complete = _joint_starting_points(sys, prob, open, x0; allow_short)
        for (_, start) in Iterators.take(ranked, 8)
            start in tried && continue
            push!(tried, start)
            step = stepper(sys, prob, open, start, solver, ws, restart_budget)
            if step.success
                bound = _pe_error_bound(sys, prob, open, step.x)
                if bound <= solver.pe_error_tol
                    return _make_result(sys, prob, open, step, :identified; seed=guess, bound, workspace=ws)
                end
                push!(reduced, (bound, step))
            elseif get(step, :pe_unobservable, false)
                push!(reduced, (Inf, step))
            end
            if best === nothing || step.norm < best.norm
                best = step
            end
        end
        if complete || !prob.redox_supported
            sort!(reduced; by=entry -> (!entry[2].success, entry[1], entry[2].norm))
            for (bound, step) in reduced
                frozen_prob = _rebuild_problem(sys, prob; pe_prescribed=-step.x[open.mh])
                frozen = stepper(sys, frozen_prob, layout, step.x, solver, ws, restart_budget)
                if frozen.success && _reduced_hydrogen_polished(frozen.x, frozen_prob, sys, open, ws)
                    return _make_result(sys, frozen_prob, layout, frozen, :unresolved; seed=guess,
                                        bound, input_pe=prob.pe_prescribed, workspace=ws)
                end
            end
            complete && break
        end
    end
    if best.success
        best = merge(best, (success=false, reason="reduced pe system failed polishing"))
    end
    return _make_result(sys, prob, open, best, :unresolved; seed=guess, workspace=ws)
end

function equilibrate(solver::LMANCPSolver, sys::CompiledSystem, input::ExtensiveProblem;
                     x0=nothing, ws::Union{Nothing,EquilibriumWorkspace{Float64}}=nothing)
    return _solve_equilibrium(solver, sys, input, x0, ws) do system, problem, layout, initial, backend, workspace, restart_budget
        _newton(system, problem, layout, initial, backend, workspace; restart_budget)
    end
end

function _pool_index(sys, label)
    original = String(label)
    canonical = _canonical_element(original)
    mapped = get(sys.element_pools, original, get(sys.element_pools, canonical, canonical))
    idx = findfirst(==(mapped), sys.elements)
    idx !== nothing && return idx
    parent = _element_parent(canonical)
    if parent != canonical && sys.redox_mode !== :free
        throw(ArgumentError("oxidation state $label is not an independent conservation pool in the compiled system"))
    end
    candidates = findall(k -> _element_parent(k) == parent, sys.elements)
    length(candidates) == 1 && return only(candidates)
    throw(ArgumentError("element $label does not map to a unique conservation pool"))
end

function _aqueous_inventory(result)
    sys, moles = result.system, result.moles
    return (; b=sys.elem_matrix*moles, O=dot(sys.species_o, moles),
            q=dot(sys.species_q, moles), charge=dot(sys.species_charge, moles))
end

function _explicit_redox_inventory(input)
    pools = Dict{String,Set{String}}()
    for (label, value) in input
        value > 0 || continue
        key = _canonical_element(label)
        parent = _element_parent(key)
        parent == key && continue
        push!(get!(Set{String}, pools, parent), key)
    end
    return any(states -> length(states) > 1, values(pools))
end

function _uncoupled_speciation(sys, input; tc, patm, mass_water, pH, fixed_pH, pe, units, solver)
    masters, valences = _master_tables(sys.database)
    mapped = Dict{String,Float64}()
    for (label, value) in input
        key = _canonical_element(label)
        if key == _element_parent(key) && length(get(valences, key, String[])) > 1
            native = filter(state -> masters[state] == masters[key], valences[key])
            length(native) == 1 || throw(ArgumentError("ambiguous initial oxidation state for element $key"))
            key = only(native)
        end
        mapped[key] = get(mapped, key, 0.) + value
    end
    aux = compile_system(sys.database; elements=sort!(collect(keys(mapped))), redox_mode=:nonredox)
    return speciate(aux, mapped; tc, patm, mass_water, pH, fixed_pH, pe, units, solver)
end

"""Initialize aqueous speciation and use the converged state to establish extensive inventories for elements, oxygen, H−2O, and charge."""
function speciate(sys::CompiledSystem, molalities::AbstractDict{<:AbstractString,<:Real};
                 tc=25.0, patm=1.0, mass_water=1.0, pH=7.0, fixed_pH=true, pe=nothing,
                 charge_element=nothing, units=:mol, solver=LMANCPSolver())
    units in (:mol, :mmol) || throw(ArgumentError("concentration units must be :mol or :mmol"))
    all(v -> isfinite(v) && v >= 0, values(molalities)) || throw(ArgumentError("concentrations must be finite and nonnegative"))
    mass_water >= MIN_WATER_MASS || throw(ArgumentError("initial water mass must be at least 1e-10 kg"))
    if sys.redox_mode === :free && pe === nothing
        _, valences = _master_tables(sys.database)
        for label in keys(molalities)
            key = _canonical_element(label)
            key == _element_parent(key) && length(get(valences, key, String[])) > 1 &&
                throw(ArgumentError("free pe mode requires an explicit initial pe for parent element $key"))
        end
    end
    seed = pe === nothing ? 4.0 : Float64(pe)
    water = Float64(mass_water)
    b = zeros(nelements(sys))
    factor = water * (units === :mmol ? 1e-3 : 1.)
    for (label, concentration) in molalities
        b[_pool_index(sys, label)] += factor * concentration
    end
    balance = charge_element === nothing ? 0 : _pool_index(sys, charge_element)
    supported = sys.redox_mode === :free && _explicit_redox_inventory(molalities)
    q_initial = 0.
    if supported
        independent = _uncoupled_speciation(sys, molalities; tc, patm, mass_water, pH, fixed_pH, pe=seed, units, solver)
        q_initial = independent.problem.B_H2O
    end
    prob = ExtensiveProblem(sys; tc=Float64(tc), patm=Float64(patm), b_elements=b, B_O=water/GFW_WATER,
                            B_H2O=q_initial, fixed_pH, pH_prescribed=Float64(pH), charge_element_idx=balance,
                            fixed_water_mass=true, mass_water_prescribed=water, pe_prescribed=seed,
                            phase_active_mask=falses(nphases(sys)), redox_supported=supported,
                            freeze_pe=sys.redox_mode === :free && !supported)
    result = equilibrate(sys, prob; solver)
    result.converged || error("initial aqueous speciation failed: $(result.infeasible_reason)")
    inventory = _aqueous_inventory(result)
    frozen = _rebuild_problem(sys, result.problem; b_elements=inventory.b, B_O=inventory.O, B_H2O=inventory.q,
                               Q_target=inventory.charge)
    snapshot = (; x=result.x, success=true, infeasible=false, iterations=result.iterations,
                norm=result.max_scaled_residual, reason="")
    input_pe = sys.redox_mode === :nonredox || pe === nothing ? nothing : seed
    return _make_result(sys, frozen, result.layout, snapshot, result.pe_status;
                        seed=result.pe_guess, bound=result.pe_err_bound, input_pe)
end

_problem(prob::ExtensiveProblem) = prob
_problem(result::EquilibriumResult) = result.problem

function _next_seed(source::ExtensiveProblem)
    return (; water=source.mass_water_prescribed, pH=source.pH_prescribed, pe=source.pe_prescribed,
            amounts=source.phase_start)
end
function _next_seed(source::EquilibriumResult)
    source.converged || throw(ArgumentError("cannot transform an unconverged equilibrium state"))
    pe = something(source.pe_final, source.pe_guess, source.problem.pe_prescribed)
    return (; water=source.mass_water, pH=source.pH, pe,
            amounts=[max(0., source.x[i]) for i in source.layout.pp])
end

"""Add finite phase inventories. Dictionary values are `(target_si, initial_mol)` or equivalent named tuples."""
function with_phases(source, sys::CompiledSystem, phase_specs; fixed_pH=false, fixed_water_mass=false)
    prob, seed = _problem(source), _next_seed(source)
    b, target, active, amounts = copy(prob.b_elements), copy(prob.si_inputs), copy(prob.phase_active_mask), copy(seed.amounts)
    O, q = prob.B_O, prob.B_H2O
    for (name, spec) in phase_specs
        p = phase_index(sys, name)
        p === nothing && throw(ArgumentError("phase $name was not compiled"))
        si, moles = if spec isa NamedTuple
            (haskey(spec, :target_log_p) ? spec.target_log_p : spec.target_si), spec.initial_mol
        else
            spec
        end
        isfinite(moles) && moles >= 0 && isfinite(si) || throw(ArgumentError("invalid inventory or target for phase $name"))
        active[p], target[p] = true, si
        amounts[p] += moles
        b .+= view(sys.phase_elem, :, p) .* moles
        O += sys.phase_o[p] * moles
        q += sys.phase_q[p] * moles
    end
    return _rebuild_problem(sys, prob; b_elements=b, B_O=O, B_H2O=q, si_targets=target,
                            phase_active_mask=active, phase_start=amounts, fixed_pH, fixed_water_mass,
                            mass_water_prescribed=seed.water, pH_prescribed=seed.pH,
                            pe_prescribed=seed.pe, freeze_pe=false,
                            charge_element_idx=fixed_pH ? prob.charge_element_idx : 0)
end

"""Update temperature, pressure, and the solver's initial guess while preserving extensive inventories."""
function with_tp(source, sys::CompiledSystem; tc, patm)
    prob, seed = _problem(source), _next_seed(source)
    return _rebuild_problem(sys, prob; tc, patm, phase_start=seed.amounts,
                            mass_water_prescribed=seed.water, pH_prescribed=seed.pH, pe_prescribed=seed.pe)
end

function _reaction_inventory(reaction)
    if reaction isa Pair
        name, amount = reaction
        return Dict(atom => count*amount for (atom, count) in parse_formula_strict(name))
    elseif reaction isa AbstractString
        return parse_formula_strict(reaction)
    end
    return reaction
end

"""Add absolute reaction amounts in moles. Accept an element dictionary, a formula=>moles pair, or a formula representing one mole."""
function add_reaction(source, sys::CompiledSystem, formula_or_element_moles;
                      fixed_pH=false, fixed_water_mass=false)
    prob, seed = _problem(source), _next_seed(source)
    b = copy(prob.b_elements)
    O, q = prob.B_O, prob.B_H2O
    for (atom, moles) in _reaction_inventory(formula_or_element_moles)
        isfinite(moles) || throw(ArgumentError("reaction amount must be finite"))
        if atom == "O"
            O += moles
            q -= 2moles
        elseif atom == "H"
            q += moles
        else
            b[_pool_index(sys, atom)] += moles
        end
    end
    all(>=(0), b) && O >= 0 || throw(ArgumentError("reaction would produce a negative element or oxygen inventory"))
    return _rebuild_problem(sys, prob; b_elements=b, B_O=O, B_H2O=q, fixed_pH,
                            fixed_water_mass, mass_water_prescribed=seed.water, pH_prescribed=seed.pH,
                            pe_prescribed=seed.pe, phase_start=seed.amounts, freeze_pe=false,
                            charge_element_idx=fixed_pH ? prob.charge_element_idx : 0)
end

"""Mix aqueous inventories from converged results using the specified weights. Weight temperature, pressure, and the initial pe by water mass."""
function mix_problems(sys::CompiledSystem, results_and_weights;
                      tc=nothing, patm=nothing, phases=nothing, redox_mode=sys.redox_mode)
    redox_mode === sys.redox_mode || throw(ArgumentError("mixing redox_mode does not match the compiled system"))
    b = zeros(nelements(sys))
    O = q = charge = mass = temperature = pressure = ph_seed = pe_seed = 0.
    supported = false
    for (result, weight) in results_and_weights
        result.converged || throw(ArgumentError("cannot mix unconverged states"))
        isfinite(weight) && weight >= 0 || throw(ArgumentError("mixing weights must be finite and nonnegative"))
        iszero(weight) && continue
        inventory = _aqueous_inventory(result)
        for (j, label) in enumerate(result.system.elements)
            iszero(inventory.b[j]) && continue
            b[_pool_index(sys, label)] += weight * inventory.b[j]
        end
        O += weight*inventory.O
        q += weight*inventory.q
        charge += weight*inventory.charge
        water = weight*result.mass_water
        mass += water
        temperature += water*result.problem.tc
        pressure += water*result.problem.patm
        ph_seed += water*result.pH
        pe_seed += water*something(result.pe_final, result.pe_guess, result.problem.pe_prescribed)
        supported |= result.problem.redox_supported
    end
    mass >= MIN_WATER_MASS || throw(ArgumentError("water mass after mixing must be at least 1e-10 kg"))
    prob = ExtensiveProblem(sys; tc=something(tc, temperature/mass), patm=something(patm, pressure/mass),
                            b_elements=b, B_O=O, B_H2O=q, Q_target=charge, mass_water_prescribed=mass,
                            pH_prescribed=ph_seed/mass, pe_prescribed=pe_seed/mass,
                            phase_active_mask=falses(nphases(sys)), redox_supported=supported)
    return phases === nothing ? prob : with_phases(prob, sys, phases)
end

function _run_equilibrium_chunks(f, n, threaded, ntasks)
    ntasks > 0 || throw(ArgumentError("task count must be positive"))
    iszero(n) && return nothing
    chunks = min(ntasks, n)
    if threaded && chunks > 1 && Threads.nthreads() > 1
        @sync for k in 1:chunks
            interval = (fld((k-1)*n,chunks)+1):fld(k*n,chunks)
            Threads.@spawn f(interval)
        end
    else
        for k in 1:chunks
            interval = (fld((k-1)*n,chunks)+1):fld(k*n,chunks)
            f(interval)
        end
    end
    return nothing
end

_retry_inherited(::AbstractEquilibriumSolver) = true
_solver_workspace(::AbstractEquilibriumSolver, sys) = nothing
_solver_workspace(::LMANCPSolver, sys) = EquilibriumWorkspace(sys)

"""
    batch_solve!(results, sys, problems; x0s=nothing, solver=LMANCPSolver(),
                 threaded=true, ntasks=Threads.nthreads(), warm_start_in_chunk=false)

Each contiguous chunk owns a workspace and preserves input order. Warm starts stay within a chunk, and explicit initial guesses take precedence.
"""
function batch_solve!(results::AbstractVector{EquilibriumResult}, sys::CompiledSystem,
                      problems::AbstractVector{<:ExtensiveProblem};
                      x0s::Union{Nothing,AbstractVector}=nothing, diagnostics::Union{Nothing,AbstractVector}=nothing,
                      solver::AbstractEquilibriumSolver=LMANCPSolver(), threaded::Bool=true,
                      ntasks::Int=Threads.nthreads(), warm_start_in_chunk::Bool=false)
    Base.require_one_based_indexing(results, problems)
    n = length(problems)
    length(results) == n || throw(DimensionMismatch("result count does not match the problem count"))
    if x0s !== nothing
        Base.require_one_based_indexing(x0s)
        length(x0s) == n || throw(DimensionMismatch("initial guess count does not match the problem count"))
    end
    if diagnostics !== nothing
        Base.require_one_based_indexing(diagnostics)
        length(diagnostics) == n || throw(DimensionMismatch("diagnostic record count does not match the problem count"))
        if threaded
            owned = IdDict{Any,Nothing}()
            for info in diagnostics
                info === nothing && continue
                haskey(owned,info) && throw(ArgumentError("parallel tasks cannot share a diagnostic record"))
                owned[info] = nothing
            end
        end
    end
    _run_equilibrium_chunks(n, threaded, ntasks) do interval
        workspace = _solver_workspace(solver, sys)
        previous = nothing
        for i in interval
            explicit = x0s === nothing ? nothing : x0s[i]
            inherited = warm_start_in_chunk && explicit === nothing && previous !== nothing
            start = inherited ? previous : explicit
            info = diagnostics === nothing ? nothing : diagnostics[i]
            result = equilibrate(sys, problems[i]; solver, x0=start, ws=workspace, diagnostics=info)
            if inherited && !result.converged && _retry_inherited(solver)
                result = equilibrate(sys, problems[i]; solver, ws=workspace, diagnostics=info)
            end
            results[i] = result
            previous = warm_start_in_chunk && result.converged ? result.x : nothing
        end
    end
    return results
end

"""Allocate a result array and solve the batch."""
function batch_solve(sys::CompiledSystem, problems::AbstractVector{<:ExtensiveProblem}; kwargs...)
    return batch_solve!(Vector{EquilibriumResult}(undef, length(problems)), sys, problems; kwargs...)
end
