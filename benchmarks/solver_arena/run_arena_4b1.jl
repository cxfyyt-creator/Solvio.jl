using GeoChem, JSON3, LinearAlgebra, SHA, Statistics

include("inputs.jl")
include("report.jl")

const SOLVERS = (("fb",LMANCPSolver(ncp=:fb)),("min",LMANCPSolver(ncp=:min)),("xlma",XLMASolver()))
const INPUT_FILES = ("cases.json","provenance.json","reference_recheck.json")

case_key(p) = (p.case,p.step)
value_or_missing(x) = isfinite(x) ? x : missing

function trial_solve(p::ArenaPoint, solver)
    local result
    t = time_ns()
    try
        result = equilibrate(p.system,p.problem;x0=p.x0,solver)
    catch err
        err isa InterruptException && rethrow()
        return (;result=nothing,us=(time_ns()-t)/1e3,reason=sprint(showerror,err))
    end
    return (;result,us=(time_ns()-t)/1e3,reason=result.infeasible_reason)
end

function quality(p,z)
    sys, prob, layout = z.system,z.problem,z.layout
    ws = EquilibriumWorkspace(sys)
    r = residual!(similar(z.x),z.x,prob,sys,layout,ws)
    physical = physical_convergence_check(z.x,prob,sys,layout,ws)
    polished = GeoChem._inventory_polished(r,prob,layout)
    rows = [e for e in layout.mb if e != layout.charge_element_idx]
    enforced = vcat(collect(layout.mb),layout.fixed[layout.cb] ? Int[] : [layout.cb],
                    layout.fixed[layout.mh2o] ? Int[] : [layout.mh2o],
                    layout.mh == 0 || layout.fixed[layout.mh] ? Int[] : [layout.mh])
    balance = maximum(abs,r[enforced];init=0.)
    if z.pe_status === :unresolved && prob.redox_supported
        stock = FrozenSecond.inventory(sys,z.moles,z.phase_moles)
        q = abs(stock.q-prob.B_H2O)
        balance = max(balance,q)
        polished &= q <= GeoChem._inventory_accuracy(prob.B_H2O)
    end
    delta_pH = haskey(p.reference,"pH") ? z.pH-p.reference["pH"] : missing
    delta_pe = z.pe_final !== nothing && haskey(p.reference,"pe") ? z.pe_final-p.reference["pe"] : missing
    si, phase_delta = Float64[],Float64[]
    for (i,name) in enumerate(sys.phase_names)
        k = "si:"*name
        ref = get(p.reference,k,-99.99)
        ref > -99.98 && push!(si,abs(z.phase_si[i]-ref))
        k = "n:"*name
        haskey(p.reference,k) && push!(phase_delta,abs(z.phase_moles[i]-p.reference[k]))
    end
    phases = findall(prob.phase_active_mask)
    depleted = [i for i in phases if z.phase_si[i]-prob.si_targets[i] < -1e-8]
    trace_relative = [abs(r[e])/prob.b_elements[e] for e in rows if 0<prob.b_elements[e]<=2.1e-10]
    return (;physical,polished,balance=value_or_missing(balance),delta_pH,delta_pe,
            delta_SI=isempty(si) ? missing : maximum(si),
            delta_phase_mol=isempty(phase_delta) ? missing : maximum(phase_delta),
            n_active=count(i->z.phase_status[i]===:active,phases),
            stable_phases=join((sys.phase_names[i] for i in phases if z.phase_status[i]===:active),";"),
            n_depleted=length(depleted),n_exact_zero=count(i->iszero(z.phase_moles[i]),depleted),
            max_depleted_mol=maximum(i->abs(z.phase_moles[i]),depleted;init=0.),
            trace_relative=isempty(trace_relative) ? missing : maximum(trace_relative))
end

const MISSING_QUALITY = (;physical=false,polished=false,balance=missing,delta_pH=missing,delta_pe=missing,
    delta_SI=missing,delta_phase_mol=missing,n_active=missing,stable_phases=missing,n_depleted=missing,
    n_exact_zero=missing,max_depleted_mol=missing,trace_relative=missing)

function output_row(p, solver, trial)
    z = trial.result
    q = z === nothing || !GeoChem._valid_coordinates(z.x,z.layout) ? MISSING_QUALITY : quality(p,z)
    ok = z !== nothing && z.converged && q.physical && q.polished
    reason = z !== nothing && z.converged && !ok ? "independent physical or absolute conservation check failed" : benchmark_reason(trial.reason)
    return (;family=p.family,case=p.case,step=p.step,archive_mode=p.archive_mode,counted=true,
            description=p.description,level=p.level,tc=p.problem.tc,patm=p.problem.patm,solver,
            explicit_x0=p.x0!==nothing,converged=ok,reported_converged=z!==nothing && z.converged,
            iterations=z===nothing ? missing : z.iterations,elapsed_us=trial.us,
            reason,last_step=z===nothing ? missing : value_or_missing(z.last_step),
            residual=z===nothing ? missing : value_or_missing(z.max_scaled_residual),
            phase_switches=z===nothing ? missing : z.phase_switches,
            pe_status=z===nothing ? missing : z.pe_status,
            I=z===nothing ? missing : value_or_missing(z.ionic_strength),
            aw=z===nothing ? missing : value_or_missing(z.water_activity),q...)
end

function experiment(points; deduplicate=false, with_sensitivity=false)
    output = NamedTuple[]
    seen = Dict{Tuple{String,Int},Tuple{ArenaPoint,Vector{NamedTuple}}}()
    for (i,p) in enumerate(points)
        key = case_key(p)
        counted = !deduplicate || !haskey(seen,key)
        if counted
            solutions = [trial_solve(p,solver) for (_,solver) in SOLVERS]
            rows = [output_row(p,name,trial) for ((name,_),trial) in zip(SOLVERS,solutions)]
            if with_sensitivity
                certificates = [row.converged ? implicit_sensitivity(p.system,t.result; include_si_targets=true,
                                include_Q_target=true) : nothing for (row,t) in zip(rows,solutions)]
                ref = findfirst(s->s!==nothing && s.certificate.smooth,certificates)
                rows = [merge(row,sensitivity_fields(s,ref===nothing ? nothing : certificates[ref],
                             ref===nothing ? missing : SOLVERS[ref][1])) for (row,s) in zip(rows,certificates)]
            end
            deduplicate && (seen[key]=(p,rows))
        else
            original, original_rows = seen[key]
            p.problem === original.problem && p.reference == original.reference || error("Duplicate archive inputs differ")
            rows = [merge(row,(archive_mode=p.archive_mode,counted=false,elapsed_us=missing)) for row in original_rows]
        end
        append!(output,rows)
        (i%25==0 || i==length(points)) && (println(p.family," ",i,"/",length(points));flush(stdout))
    end
    return output
end

function sensitivity_fields(s,ref,ref_name)
    s === nothing && return (;certificate=:solve_failed,cond_Fx=missing,phase_certificate=missing,
                             derivative_reference=missing,max_derivative_delta=missing,max_normalized_derivative_delta=missing)
    cert = s.certificate
    max_abs,max_rel = missing,missing
    if cert.smooth && ref!==nothing && cert.pe_status===ref.certificate.pe_status &&
       cert.phase_status==ref.certificate.phase_status
        with_pe = cert.pe_status===:identified
        a = FrozenSecond.sensitivity_matrix(s;report_pe=with_pe)
        b = FrozenSecond.sensitivity_matrix(ref;report_pe=with_pe)
        if all(isfinite,a) && all(isfinite,b)
            max_abs = maximum(abs,a-b)
            max_rel = maximum(abs.(a-b)./max.(1.,abs.(a),abs.(b)))
        end
    end
    return (;certificate=cert.status,cond_Fx=value_or_missing(cert.cond_Fx),
             phase_certificate=join(cert.phase_status,";"), derivative_reference=ref_name,
             max_derivative_delta=max_abs,max_normalized_derivative_delta=max_rel)
end

function check_environment()
    Threads.nthreads()==1 || error("The arena requires one Julia thread")
    BLAS.set_num_threads(1)
    for name in ("TEMP","TMP")
        isdir(get(ENV,name,"")) && !occursin(r"[\s#]",ENV[name]) ||
            error("Set $name to an existing directory without spaces or #")
    end
end

function main()
    check_environment()
    first_set,second_set = first_batch(),second_batch()
    official = vcat(first_set,second_set)
    @assert length(first_set)==107 && length(second_set)==98
    @assert length(unique(case_key.(official)))==192
    # Eager untimed warm-up for both model paths and all backends.
    for pt in (first(official),only(p for p in first_set if p.case=="ext04_ex17b" && p.step==2),
               only(p for p in first_set if p.case=="ext03_ex5" && p.step==2))
        for (name,solver) in SOLVERS
            output_row(pt,name,trial_solve(pt,solver))
        end
    end
    isempty(ARGS) || error("Expected no arguments")
    seed,trace,band = seed_perturbations(official),trace_metals(),transition_band()
    sample = derivative_sample(official,seed,trace,band)
    official_rows = experiment(official;deduplicate=true)
    stress_rows = vcat(experiment(seed),experiment(trace),experiment(band),
                       experiment(sample;with_sensitivity=true))
    output=mkpath(joinpath(BENCHMARK_OUTPUT,"solver_arena"))
    write_csv(joinpath(output,"results_4b1_official_cold.csv"),official_rows)
    write_csv(joinpath(output,"results_4b1_stress.csv"),stress_rows)
    write_report(joinpath(output,"REPORT_4B1.md"),official_rows,stress_rows)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
