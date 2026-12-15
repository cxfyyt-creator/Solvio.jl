using JSON3, Test

const _BENCHMARK_DIR = joinpath(@__DIR__, "benchmarks")
const _BENCHMARK_HEADERS = ("SOLUTION", "EQUILIBRIUM_PHASES", "REACTION_TEMPERATURE", "MIX", "REACTION", "END")

function _benchmark_blocks(path)
    blocks = NamedTuple{(:kind,:id,:body),Tuple{String,Int,Vector{Vector{String}}}}[]
    for raw in eachline(path)
        text = strip(first(split(raw, '#'; limit=2, keepempty=true)))
        isempty(text) && continue
        tokens = String.(split(text))
        if first(tokens) in _BENCHMARK_HEADERS
            first(tokens) == "END" && break
            push!(blocks, (kind=first(tokens), id=parse(Int, tokens[2]), body=Vector{String}[]))
        else
            isempty(blocks) && error("Missing benchmark input blocks")
            push!(last(blocks).body, tokens)
        end
    end
    return blocks
end

function _benchmark_solution(block)
    tc = 25.0
    pH = 7.0
    pe = 4.0
    water = 1.0
    patm = 1.0
    units = :mmol
    fixed_pH = true
    charge_element = nothing
    m = Dict{String,Float64}()
    for row in block.body
        name = lowercase(row[1])
        if name == "temp"
            tc = parse(Float64, row[2])
        elseif name == "ph"
            pH = parse(Float64, row[2])
            fixed_pH = length(row) < 3 || lowercase(row[3]) != "charge"
        elseif name == "pe"
            pe = parse(Float64, row[2])
        elseif name == "units"
            units = row[2] == "mol/kgw" ? :mol : row[2] == "mmol/kgw" ? :mmol :
                    error("Unsupported benchmark concentration unit $(row[2])")
        elseif name in ("water", "-water")
            water = parse(Float64, row[2])
        elseif name == "pressure"
            patm = parse(Float64, row[2])
        else
            m[row[1]] = parse(Float64, row[2])
            if length(row) >= 3 && lowercase(row[3]) == "charge"
                charge_element = row[1]
            end
        end
    end
    return (; m, tc, pH, pe, mass_water=water, patm, units, fixed_pH, charge_element)
end

function _benchmark_phases(block)
    return Dict(row[1] => (target_si=parse(Float64, row[2]), initial_mol=parse(Float64, row[3]))
                for row in block.body)
end

# The physical audit recomputes inventories from database formulas and the original phase coordinates, independently of residual! and its matrices.
function _audit_add!(ledger, source, factor=1)
    for (key, amount) in source
        ledger[key] = get(ledger, key, BigFloat(0)) + BigFloat(factor)*amount
    end
    return ledger
end

function _audit_atoms!(ledger, atoms, amount)
    for (atom, count) in atoms
        ledger[atom] = get(ledger, atom, BigFloat(0)) + BigFloat(count)*amount
    end
    q = BigFloat(get(atoms, "H", 0.)) - 2BigFloat(get(atoms, "O", 0.))
    ledger["H-2O"] = get(ledger, "H-2O", BigFloat(0)) + q*amount
    return ledger
end

function _audit_phase_inventory(result)
    sys = result.system
    ledger = Dict{String,BigFloat}()
    for (p, name) in enumerate(sys.phase_names)
        result.problem.phase_active_mask[p] || continue
        n = BigFloat(result.x[result.layout.pp[p]])
        _audit_atoms!(ledger, parse_formula_strict(sys.database.phases[name].formula), n)
    end
    return ledger
end

function _audit_inventory(result; aqueous_only=false)
    sys, W = result.system, BigFloat(result.mass_water)
    ledger = Dict{String,BigFloat}("charge"=>0)
    for (i,name) in enumerate(sys.species_names)
        n = W * BigFloat(result.molality[i])
        iszero(n) && continue
        record = sys.database.species[name]
        _audit_atoms!(ledger, Solvio.parse_species_composition(record), n)
        ledger["charge"] += n*BigFloat(record.charge)
    end
    aqueous_only || _audit_add!(ledger, _audit_phase_inventory(result))
    return ledger
end

function _audit_target(result)
    prob, sys = result.problem, result.system
    ledger = Dict("O"=>BigFloat(prob.B_O), "H-2O"=>BigFloat(prob.B_H2O),
                  "H"=>2BigFloat(prob.B_O)+BigFloat(prob.B_H2O), "charge"=>BigFloat(prob.Q_target))
    for (label, amount) in zip(sys.elements, prob.b_elements)
        parent = Solvio._element_parent(label)
        ledger[parent] = get(ledger, parent, BigFloat(0)) + BigFloat(amount)
    end
    return ledger
end

function _audit_difference(x, y)
    return maximum((abs(get(x,k,0)-get(y,k,0)) for k in union(keys(x), keys(y))); init=BigFloat(0))
end

function _audit_stage!(audits, result, previous, cumulative)
    measured = _audit_inventory(result)
    audits[1] = max(audits[1], _audit_difference(measured, _audit_target(result)))
    audits[2] = max(audits[2], _audit_difference(measured, previous))
    audits[3] = max(audits[3], _audit_difference(measured, cumulative))
    return measured
end

function _audit_phase_formulas(sys)
    worst = BigFloat(0)
    for name in sys.phase_names
        record = sys.database.phases[name]
        formula, net = Dict{String,BigFloat}(), Dict{String,BigFloat}()
        _audit_atoms!(formula, parse_formula_strict(record.formula), BigFloat(1))
        for (species, amount) in record.aqueous_stoich
            atoms = Solvio.parse_species_composition(sys.database.species[species])
            _audit_atoms!(net, atoms, BigFloat(amount))
        end
        worst = max(worst, _audit_difference(formula, net))
    end
    return worst
end

function _benchmark_equilibrate(sys, prob; x0=nothing)
    r = equilibrate(sys, prob; x0)
    r.converged || error("Equilibrium failed: $(r.infeasible_reason). Iterations $(r.iterations). Scaled residual $(r.max_scaled_residual)")
    return r
end

function _benchmark_case(db, case, audits)
    blocks = _benchmark_blocks(joinpath(_BENCHMARK_DIR, case.geochem_input))
    sources = Dict(b.id => _benchmark_solution(b) for b in blocks if b.kind == "SOLUTION")
    pool_names = unique(String[k for s in values(sources) for k in keys(s.m)])
    phase_names = unique(String[row[1] for b in blocks if b.kind == "EQUILIBRIUM_PHASES" for row in b.body])
    mode = case.pe_expectation.status == "prescribed" ? :fixed : :free
    sys = compile_system(db; elements=sort!(pool_names), phases=phase_names, redox_mode=mode)
    audits[4] = max(audits[4], _audit_phase_formulas(sys))
    states = Dict{Int,EquilibriumResult}()
    totals = Dict{Int,Dict{String,BigFloat}}()
    steps = EquilibriumResult[]
    for b in blocks
        id = b.id
        if b.kind == "SOLUTION"
            s = sources[id]
            states[id] = speciate(sys, s.m; s.tc, s.patm, s.mass_water, s.pH, s.fixed_pH, s.pe,
                                   s.charge_element, s.units)
            totals[id] = _audit_inventory(states[id])
            # Compute initial totals from the input concentrations and specified water mass, independently of the solved inventory.
            prescribed = copy(totals[id])
            scale = BigFloat(s.mass_water) * (s.units === :mmol ? BigFloat(1)/1000 : BigFloat(1))
            adjustable = s.charge_element === nothing ? "" : Solvio._element_parent(s.charge_element)
            for key in sys.elements
                parent = Solvio._element_parent(key)
                parent == adjustable || (prescribed[parent] = 0)
            end
            for (key, molality) in s.m
                parent = Solvio._element_parent(key)
                parent == adjustable && continue
                prescribed[parent] += scale * BigFloat(molality)
            end
            audits[1] = max(audits[1], abs(BigFloat(states[id].mass_water)-BigFloat(s.mass_water)))
            _audit_stage!(audits, states[id], prescribed, prescribed)
            totals[id] = prescribed
        elseif b.kind == "EQUILIBRIUM_PHASES"
            before = states[id]
            specs = _benchmark_phases(b)
            external = Dict{String,BigFloat}()
            for (name,spec) in specs
                _audit_atoms!(external, parse_formula_strict(db.phases[name].formula), BigFloat(spec.initial_mol))
            end
            local_expected = _audit_add!(_audit_inventory(before), external)
            _audit_add!(totals[id], external)
            states[id] = _benchmark_equilibrate(sys, with_phases(before, sys, specs))
            _audit_stage!(audits, states[id], local_expected, totals[id])
        elseif b.kind == "REACTION_TEMPERATURE"
            row = only(b.body)
            length(row) == 5 && row[3] == "in" && row[5] == "steps" || error("Invalid temperature-step format")
            temps = range(parse(Float64,row[1]), parse(Float64,row[2]); length=parse(Int,row[4]))
            for tc in temps
                before = states[id]
                states[id] = _benchmark_equilibrate(sys, with_tp(before, sys; tc, patm=before.problem.patm);
                                                    x0=before.x)
                _audit_stage!(audits, states[id], _audit_inventory(before), totals[id])
                push!(steps, states[id])
            end
        elseif b.kind == "MIX"
            weights = [(parse(Int,r[1]), parse(Float64,r[2])) for r in b.body]
            mixed = [(states[source], weight) for (source,weight) in weights]
            local_expected = Dict{String,BigFloat}()
            cumulative = Dict{String,BigFloat}()
            for (source, weight) in weights
                _audit_add!(local_expected, _audit_inventory(states[source]; aqueous_only=true), weight)
                aqueous_cumulative = _audit_add!(copy(totals[source]), _audit_phase_inventory(states[source]), -1)
                _audit_add!(cumulative, aqueous_cumulative, weight)
            end
            totals[id] = cumulative
            states[id] = _benchmark_equilibrate(sys, mix_problems(sys, mixed))
            _audit_stage!(audits, states[id], local_expected, totals[id])
        elseif b.kind == "REACTION"
            reactant, step = b.body
            amount = parse(Float64, reactant[2])*parse(Float64, only(step))
            before = states[id]
            external = _audit_atoms!(Dict{String,BigFloat}(), parse_formula_strict(reactant[1]), BigFloat(amount))
            local_expected = _audit_add!(_audit_inventory(before), external)
            _audit_add!(totals[id], external)
            states[id] = _benchmark_equilibrate(sys, add_reaction(before, sys, reactant[1]=>amount))
            _audit_stage!(audits, states[id], local_expected, totals[id])
        else
            error("Unsupported benchmark block $(b.kind)")
        end
    end
    if !isempty(steps)
        length(steps) == case.stage_semantics.n_stages || error("Temperature-step count does not match the case manifest")
    end
    return states[case.expected_final_state_id], steps
end

function _benchmark_total(result, element)
    sys = result.system
    aq = sys.elem_matrix * result.moles
    return sum((aq[i] for i in eachindex(aq) if Solvio._element_parent(sys.elements[i]) == element); init=0.)
end

function _comparison_row(result, case)
    sys = result.system
    row = Dict{String,Any}("status"=>"ok", "pH"=>result.pH, "pe_status"=>String(result.pe_status),
                          "pe_final"=>result.pe_final, "pe_guess"=>result.pe_guess, "pe_input"=>result.pe_input,
                          "water_mass_kg"=>result.mass_water, "ionic_strength_mol_kgw"=>result.ionic_strength)
    for el in case.compare_totals
        total = _benchmark_total(result, el)
        row["total_$(el)_mol"] = total
        row["total_$(el)_mol_kgw"] = total / result.mass_water
    end
    row["si"] = Dict(name => result.phase_si[p] for (p,name) in enumerate(sys.phase_names))
    row["phases"] = Dict(name => Dict("remaining_mol"=>result.phase_moles[p]) for (p,name) in enumerate(sys.phase_names)
                         if result.problem.phase_active_mask[p])
    return row
end

function _write_benchmark_steps(path, case, steps)
    names = [p.name for p in case.equilibrium_phases]
    cols = vcat(["step","pH","ionic_strength_mol_kgw","water_mass_kg"],
                ["$(el)_total_mol_kgw" for el in case.compare_totals],
                ["si_$name" for name in names],
                ["$(name)_remaining_mol" for name in names])
    open(path, "w") do io
        println(io, join(cols, ','))
        for (k,r) in enumerate(steps)
            values = [Float64(k), r.pH, r.ionic_strength, r.mass_water]
            append!(values, [_benchmark_total(r, el)/r.mass_water for el in case.compare_totals])
            append!(values, [r.phase_si[phase_index(r.system,name)] for name in names])
            append!(values, [r.phase_moles[phase_index(r.system,name)] for name in names])
            println(io, join(values, ','))
        end
    end
end

function _benchmark_error_extrema(metrics)
    values = [m for m in metrics if m.comparison in ("relative","near_zero") &&
              m.delta isa Number && m.phreeqc isa Number]
    isempty(values) && return
    max_abs = maximum(m -> abs(m.delta), values)
    label(m) = replace(m.metric, r"^step[0-9]+[.]" => "")
    substantial = [m for m in values if abs(m.phreeqc) > 1e-8 &&
                   label(m) ∉ ("pH", "pe") && !startswith(label(m), "si_")]
    max_rel = maximum(m -> abs(m.delta/m.phreeqc), substantial; init=0.)
    max_ph = maximum(m -> abs(m.delta), filter(m -> label(m) == "pH", values); init=0.)
    max_si = maximum(m -> abs(m.delta), filter(m -> startswith(label(m),"si_"), values); init=0.)
    println("BENCHMARK_MAX_ABS_ALL=", max_abs, " MAX_REL_NONTRACE_NONLOG=", max_rel,
            " MAX_ABS_PH=", max_ph, " MAX_ABS_SI=", max_si)
end

@testset "Ten archived PHREEQC cases and independent conservation audit" begin
    manifest = JSON3.read(read(joinpath(_BENCHMARK_DIR, "cases.json"), String))
    out = mktempdir(; prefix="Solvio_p3_", cleanup=false)
    println("BENCHMARK_OUTPUT=", out)
    mkpath(joinpath(out, "geochem"))
    mkpath(joinpath(out, "phreeqc"))
    status, audits = Dict{String,Any}(), zeros(BigFloat, 4)
    db = load_database(:phreeqc)
    for case in manifest.cases
        name = case.stem * ".selected.csv"
        cp(joinpath(_BENCHMARK_DIR, "phreeqc_ref", name), joinpath(out, "phreeqc", name))
        try
            result, steps = _benchmark_case(db, case, audits)
            status[case.id] = _comparison_row(result, case)
            isempty(steps) || _write_benchmark_steps(joinpath(out, "geochem", case.stem*"_steps.csv"), case, steps)
        catch e
            e isa InterruptException && rethrow()
            @error "Benchmark case failed to solve" case.id exception=(e,catch_backtrace())
            status[case.id] = Dict("status"=>"failed", "reason"=>sprint(showerror,e))
        end
    end
    write(joinpath(out, "geochem", "case_status.json"), JSON3.write(status))
    python = get(ENV, "SOLVIO_PYTHON", get(ENV, "GEOCHEM_PYTHON", "python"))
    command = addenv(Cmd([python, joinpath(_BENCHMARK_DIR, "compare_results.py"), "--output", out]),
                     "PYTHONDONTWRITEBYTECODE"=>"1", "PYTHONUTF8"=>"1")
    comparison = run(ignorestatus(command))
    report = JSON3.read(read(joinpath(out, "comparison.json"), String))
    metrics = [m for case in report.cases for m in case.metrics]
    assessed = count(m -> m.passed !== nothing, metrics)
    numerical = count(m -> m.passed !== nothing && m.comparison != "categorical", metrics)
    println("BENCHMARK_COUNTS=", (report.n_metrics, assessed, numerical, report.n_failures,
                                 report.n_expected_unresolved_pe, report.n_absent_both))
    println("CONSERVATION_MAX_MOL_A_B_C_D=", Float64.(audits))
    _benchmark_error_extrema(metrics)
    @test comparison.exitcode == 0
    @test report.n_cases_passed == 10
    @test report.n_metrics == 649
    @test assessed == 637 && numerical == 627
    @test report.n_failures == 0
    @test report.n_expected_unresolved_pe == 8 && report.n_unexpected_unresolved_pe == 0
    @test report.n_absent_both == 4
    @test all(<(1e-12), audits)
end
