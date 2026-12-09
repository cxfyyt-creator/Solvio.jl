using GeoChem
using JSON3
using LinearAlgebra

finite_or_null(x::Real) = isfinite(x) ? x : nothing
parent_element(name) = first(split(name, '('))
canonical(name) = replace(name, "(+" => "(")
float_dict(object) = Dict{String,Float64}(string(key) => value for (key, value) in pairs(object))

function aqueous_totals(result)
    sys = result.system
    moles = result.moles
    values = Dict(name => value for (name, value) in zip(sys.elements, sys.elem_matrix * moles))
    totals = Dict{String,Float64}()
    for (name, value) in values
        parent = parent_element(name)
        totals[parent] = get(totals, parent, 0.0) + value
    end
    for (name, value) in totals
        values[name] = value
    end
    return values
end

function snapshot(result)
    sys, prob = result.system, result.problem
    values = Dict{String,Any}(
        "W" => finite_or_null(result.mass_water), "pH" => finite_or_null(result.pH),
        "pe" => result.pe_final, "I" => finite_or_null(result.ionic_strength),
        "aw" => finite_or_null(result.water_activity),
        "tc" => prob.tc, "patm" => prob.patm,
    )
    for (i, name) in enumerate(sys.species_names)
        values["m:" * name] = finite_or_null(result.molality[i])
    end
    for (i, name) in enumerate(sys.phase_names)
        values["si:" * name] = finite_or_null(result.phase_si[i])
        values["n:" * name] = finite_or_null(result.phase_moles[i])
    end
    for (name, value) in aqueous_totals(result)
        label = canonical(name)
        values["aqmol:" * label] = finite_or_null(value)
        values["total:" * label] = finite_or_null(value / result.mass_water)
    end
    eq_moles = [prob.phase_active_mask[i] ? result.x[j] : 0.0 for (i, j) in enumerate(result.layout.pp)]
    v = result.moles
    elements = sys.elem_matrix * v + sys.phase_elem * eq_moles
    h = dot(sys.species_h, v) + dot(sys.phase_h, eq_moles)
    o = dot(sys.species_o, v) + dot(sys.phase_o, eq_moles)
    q = dot(sys.species_q, v) + dot(sys.phase_q, eq_moles)
    charge = dot(sys.species_charge, v)
    return (
        values=values, converged=result.converged, infeasible=result.infeasible,
        reason=result.infeasible_reason, residual=finite_or_null(result.max_scaled_residual),
        iterations=result.iterations, pe_status=result.pe_status, pe_guess=result.pe_guess,
        pe_error_bound=finite_or_null(result.pe_err_bound), coupled_H2O_balance=result.layout.mh != 0 &&
            !result.layout.fixed[result.layout.mh],
        active_species=nspecies(sys), database_species=sys.total_species,
        inventory=(H=finite_or_null(h), O=finite_or_null(o), H_minus_2O=finite_or_null(q),
                   O_error=finite_or_null(o - prob.B_O), H_minus_2O_error=finite_or_null(q - prob.B_H2O),
                   element_errors=Dict(name => finite_or_null(value) for (name, value) in
                                       zip(sys.elements, elements - prob.b_elements)),
                   charge_error=finite_or_null(charge - prob.Q_target)),
    )
end

function safe_point(f, step, reference_index; kwargs...)
    try
        return (; step, reference_index, kwargs..., snapshot(f())...)
    catch e
        return (; step, reference_index, kwargs..., converged=false, reason=sprint(showerror, e),
                stage="exception", backtrace=sprint(showerror, e, catch_backtrace()))
    end
end

phase_specs(case) = Dict(string(k) => (Float64(v[1]), Float64(v[2])) for (k, v) in pairs(case.phases))

function initial(db, case)
    inputs = float_dict(case.initial)
    if case.redox == "free"
        sys = compile_system(db; elements=sort!(collect(keys(inputs))), redox_mode=:nonredox)
    else
        sys = compile_system(db; elements=sort!(collect(keys(inputs))), redox_mode=Symbol(case.redox))
    end
    return speciate(sys, inputs; tc=25.0, patm=1.0, pH=case.pH, pe=case.pe)
end

function fixed_speciation(db, case)
    inputs = float_dict(case.initial)
    elements = sort!(collect(keys(inputs)))
    notes = Dict{String,String}()
    phases = String[]
    for phase in case.si_only
        try
            compile_system(db; elements, phases=[phase], redox_mode=:fixed)
            push!(phases, phase)
        catch e
            notes[phase] = sprint(showerror, e)
        end
    end
    result = safe_point(0, 1) do
        sys = compile_system(db; elements, phases, redox_mode=:fixed)
        speciate(sys, inputs; tc=25.0, patm=1.0, pH=case.pH, pe=case.pe)
    end
    return (; points=[result], excluded_si=notes)
end

function perform_reaction(db, case)
    base = initial(db, case)
    initial_row = (; step=0, reference_index=1, cumulative_dose=0.0, seed="initial_speciation",
                   snapshot(base)...)
    points = NamedTuple[initial_row]
    mode = Symbol(case.redox)
    names = String.(case.phase_order)
    inputs = sort!(collect(keys(float_dict(case.initial))))
    if case.id == "ext03_ex5"
        inputs = ["C", "Ca", "Cl", "Fe", "Na", "S"]
    end
    sys = compile_system(db; elements=inputs, phases=names, redox_mode=mode)
    aqueous = aqueous_totals(base)
    inventory = [get(aqueous, key, 0.0) for key in sys.elements]
    base_problem = ExtensiveProblem(sys; b_elements=inventory, B_O=base.problem.B_O,
        B_H2O=base.problem.B_H2O, Q_target=base.problem.Q_target, pH_prescribed=base.pH,
        mass_water_prescribed=base.mass_water, pe_prescribed=case.pe,
        redox_supported=mode === :free, phase_active_mask=falses(nphases(sys)))
    with_stock = with_phases(base_problem, sys, phase_specs(case))
    last_result, last_index = nothing, 0
    cumulative, dose_at_last = 0.0, 0.0
    reagents = float_dict(case.reagents)
    for (i, dose) in enumerate(case.doses)
        cumulative = case.incremental ? cumulative + dose : dose
        # Preserve the exact inventory even across a failed continuation step.
        # A later step may use the most recent successful state as a starting point.
        source = case.incremental && last_result !== nothing ? last_result : with_stock
        increment = source === with_stock ? cumulative : cumulative - dose_at_last
        atoms = Dict{String,Float64}()
        for (formula, factor) in reagents, (atom, count) in parse_formula_strict(formula)
            atoms[atom] = get(atoms, atom, 0.0) + count * factor * increment
        end
        warm = source !== with_stock
        seed = warm ? "step_$last_index" : "default"
        point = safe_point(i, i + 1; cumulative_dose=cumulative, seed) do
            prob = add_reaction(source, sys, atoms)
            result = equilibrate(sys, prob; x0=warm ? source.x : nothing)
            if result.converged
                last_result, last_index, dose_at_last = result, i, cumulative
            end
            result
        end
        push!(points, point)
    end
    return (; points)
end

function pressure_sweep(db, case)
    sys = compile_system(db; elements=["C(4)"], phases=["CO2(g)"], redox_mode=:nonredox)
    points = NamedTuple[]
    for (i, (tc, patm)) in enumerate(case.pressure_cases)
        point = safe_point(i, 2i; tc, patm, seed="default") do
            base = speciate(sys, Dict{String,Float64}(); tc, patm, pH=case.pH)
            p = with_phases(base, sys, Dict("CO2(g)" => (log10(patm), 10.0)))
            equilibrate(sys, p)
        end
        if haskey(point, :values)
            tcrit, pcrit, omega = sys.phase_pr[1]
            point.values["phi"] = pr_pure_fugacity_coeff(tcrit, pcrit, omega, tc + 273.15, patm)
        end
        push!(points, point)
    end
    return (; points)
end

function run_suite(run_dir)
    cases = JSON3.read(read(joinpath(run_dir, "cases.json"), String))
    output = Dict{String,Any}()
    BLAS.set_num_threads(1)
    for case in cases
        id = case.id
        result = try
            db = load_database(Symbol(case.database))
            if case.kind == "speciate"
                fixed_speciation(db, case)
            elseif case.kind == "pressure"
                pressure_sweep(db, case)
            else
                perform_reaction(db, case)
            end
        catch e
            (; points=[], case_error=sprint(showerror, e), backtrace=sprint(showerror, e, catch_backtrace()))
        end
        output[id] = result
        n = count(x -> x.converged, result.points)
        println(id, " GeoChem converged=", n, "/", length(result.points))
        haskey(result, :case_error) && println("  ", result.case_error)
        for point in result.points
            point.converged || println("  step ", point.step, " ", point.reason)
        end
        flush(stdout)
    end
    report = (; julia=string(VERSION), julia_threads=Threads.nthreads(), blas=string(BLAS.get_config()),
              blas_threads=BLAS.get_num_threads(), solver=string(LMANCPSolver()), cases=output)
    open(joinpath(run_dir, "geochem.json"), "w") do io
        JSON3.pretty(io, report)
    end
end

length(ARGS) == 1 || error("Usage: julia --project=. test/benchmarks_ext/run_geochem.jl RUN_DIRECTORY")
run_suite(only(ARGS))
