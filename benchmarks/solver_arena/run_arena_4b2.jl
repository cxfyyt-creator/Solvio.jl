include("run_arena_4b1.jl")
const BACKENDS4B2 = (SOLVERS...,("adaptive",AdaptiveEquilibriumSolver()))

function trial4b2(p,solver;workspace=nothing,info=nothing)
    t=time_ns()
    z=equilibrate(p.system,p.problem;x0=p.x0,solver,ws=workspace,diagnostics=info)
    return (;result=z,us=(time_ns()-t)/1e3,reason=z.infeasible_reason)
end

function detail4b2(row,info)
    return merge(row,(;path=info===nothing ? missing : info.path,
          total_iterations=info===nothing ? missing : info.total_iterations,
          attempts=info===nothing ? missing : info.attempts,
          early_stops=info===nothing ? missing : info.early_stops,
          legacy_thermal_restarts=info===nothing ? missing : info.legacy_thermal_restarts,
          continuation_steps=info===nothing ? missing : info.continuation_steps,
          rejected_substeps=info===nothing ? missing : info.rejected_substeps,
          polished=info===nothing ? missing : info.polished))
end

function search4b2(points;deduplicate=false,derivatives=false,progress=true)
    seen=Dict{Tuple{String,Int},Vector{NamedTuple}}()
    output=NamedTuple[]
    for (i,p) in enumerate(points)
        key=case_key(p)
        if deduplicate && haskey(seen,key)
            append!(output,[merge(r,(archive_mode=p.archive_mode,counted=false,elapsed_us=missing)) for r in seen[key]])
            continue
        end
        trials=map(BACKENDS4B2) do (name,solver)
            d=name=="adaptive" ? AdaptiveDiagnostics() : nothing
            t=trial4b2(p,solver;info=d)
            return (;t.result,row=detail4b2(output_row(p,name,t),d))
        end
        rows=NamedTuple[t.row for t in trials]
        if derivatives
            sens=[t.row.converged ? implicit_sensitivity(p.system,t.result;include_Q_target=true,
                  include_si_targets=true) : nothing for t in trials]
            ref=findfirst(s->s!==nothing && s.certificate.smooth,sens)
            for k in eachindex(rows)
                rows[k]=merge(rows[k],sensitivity_fields(sens[k],ref===nothing ? nothing : sens[ref],
                      ref===nothing ? missing : BACKENDS4B2[ref][1]))
            end
        end
        append!(output,rows)
        deduplicate && (seen[key]=rows)
        progress && i%25==0 && (println(p.family," ",i,"/",length(points));flush(stdout))
    end
    return output
end

function profile4b2(n)
    db=load_database(:phreeqc)
    sys=compile_system(db;elements=["Ca","C(4)","Na","Cl"],phases=["Calcite","CO2(g)"])
    water=speciate(sys,Dict("Na"=>.3,"Cl"=>.3,"Ca"=>.002,"C(4)"=>.002);tc=40.,patm=30.)
    base=with_phases(water,sys,Dict("Calcite"=>(0.,.5),"CO2(g)"=>(1.,1.0)))
    problems=[GeoChem._rebuild_problem(sys,base;tc=40+65f,patm=30+120f,si_targets=[p=="CO2(g)" ?
              log10(10+35f) : 0. for p in sys.phase_names]) for f in range(0.,1.;length=n)]
    prior=equilibrate(sys,first(problems))
    xs=Vector{Float64}[]
    for p in problems
        push!(xs,prior.x)
        candidate=equilibrate(sys,p;x0=prior.x)
        candidate.converged || error("Shared profile seed preparation failed")
        prior=candidate
    end
    rows=NamedTuple[]
    for (name,s) in BACKENDS4B2
        work=GeoChem._solver_workspace(s,sys)
        info=name=="adaptive" ? AdaptiveDiagnostics() : nothing
        point(i)=ArenaPoint("Warm-profile","carbonate_profile",i,"","common previous-cell seed",sys,problems[i],
                            Dict{String,Float64}(),xs[i],Float64(i))
        trial4b2(point(1),s;workspace=work,info)
        repetitions = [NamedTuple[] for _ in 1:5]
        for sample in repetitions, i in eachindex(problems)
            p=point(i)
            t=trial4b2(p,s;workspace=work,info)
            push!(sample,detail4b2(output_row(p,name,t),info))
        end
        elapsed = [sum(r.elapsed_us for r in sample) for sample in repetitions]
        append!(rows,repetitions[argmin(abs.(elapsed.-median(elapsed)))])
    end
    return rows
end

function summary4b2(io,group,rows)
    for (name,_) in BACKENDS4B2
        a=filter(r->r.solver==name,rows)
        b=filter(r->r.converged,a)
        mdrow(io,group,name,"$(length(b))/$(length(a))",
              "$(fmt(medianvalue(b,:iterations))) / $(fmt(maxvalue(b,:iterations)))",
              sum(available(a,:elapsed_us);init=0.)/1000,"$(sum(available(b,:n_exact_zero);init=0))/$(sum(available(b,:n_depleted);init=0))",
              maxvalue(b,:balance),maxabsvalue(b,:delta_pH),maxabsvalue(b,:delta_pe),maxvalue(b,:delta_SI))
    end
end

function report4b2(path,official,stress,warm)
    independent=filter(r->r.counted,official)
    open(path,"w") do io
        println(io,"# GeoChem phase 4B-2 adaptive solver arena\n")
        println(io,"## Read-only diagnostics\n")
        println(io,"- Ext-10 frozen traces at 60 °C, steps 4 and 8: Newton |ΔMH| at iteration 40 is 16.83 and 32.04. The pe limit reduces α to 0.1485 and 0.0780, then Armijo backtracking halves it 8 times to 5.80e-4 and 3.05e-4. At iteration 80 the largest scaled residuals are U conservation at 0.01682 and Gibbsite complementarity at 0.03411. Water activity is about 0.9985 and the listed accepted steps use damping 0.")
        println(io,"- At Ext-10 25 °C step 4, Armijo backtracking persists at iteration 40. Al limits the step before MH, with α=2.71e-3. The solve converges at iteration 52. Holding the 60 °C inventories fixed, continuation from 25 °C through 35/45/55/60 °C takes 7 final correction steps at each of the five difficult points.")
        println(io,"- Stress-1 Ext-07a point 9 starts at log10(m_CO₂)=4.18. Osmotic water activity has overflowed, its residual row is −Inf, and the first nonfinite Jacobian entry lies in that row at the Cl coordinate. Point 10 starts at log10(m_Cl)=3.48 and initially limits the γ direction to 3.74e-5 in one step.")
        println(io,"- Stress-1 Ext-07b point 13 starts at log10(m_BaSO₄)=8.65 with an oxygen balance error of about 1.79e9 mol. Trial step 20 reaches the water-activity coordinate cap of 10³ and the final scaled residual is 467.86. Recovery discards these external coordinates and reinitializes with the same physical inventories.")
        println(io,"\nThe diagnostic script `diagnose_4b2.jl` loads an instrumented copy from the frozen commit and checks coordinates against the original solver.\n")
        println(io,"## Four-solver measurements\n")
        println(io,"| Cases | Algorithm | Passed | Median / max returned iterations | Total ms | Exact undersaturated-phase zeros | Max balance error mol | Max ΔpH | Max Δpe | Max ΔSI |")
        println(io,"|---|---|---:|---:|---:|---:|---:|---:|---:|---:|")
        summary4b2(io,"Official 192",independent)
        for family in ("Stress-1","Stress-2","Stress-3","Stress-4")
            summary4b2(io,family,filter(r->r.family==family,stress))
        end
        summary4b2(io,"Warm starts 1000",warm)
        for (group,f) in (("Ext-04",r->startswith(r.case,"ext04")),
                          ("Ext-06/20",r->r.case=="ext06" && r.step==20),
                          ("Ext-09",r->r.case=="ext09"),
                          ("Ext-10 60 °C/4–8",r->r.case=="ext10_60" && r.step in 4:8))
            summary4b2(io,group,filter(f,independent))
        end
        println(io,"\nThe cold-start CSV retains all 205 archive records, of which 13 duplicate Ext-09 rows are untimed. Each official and stress family is warmed up in full before timing. Warm starts share the preceding grid-point coordinates. The reported total is the median across five sweeps. Exact zero counts include enabled phases with SI at least 1e-8 below their targets.\n")
        println(io,"## Adaptive paths\n")
        println(io,"| Test group | Path | Cases | Proportion | Median / max total iterations | Early stops | Accepted / rejected substeps |")
        println(io,"|---|---|---:|---:|---:|---:|---:|")
        for (group,rows) in (("Official",independent),("Stress",stress),("Warm starts",warm))
            a=filter(r->r.solver=="adaptive",rows)
            for name in sort!(unique(r.path for r in a))
                b=filter(r->r.path===name,a)
                mdrow(io,group,name,length(b),100length(b)/length(a),
                      "$(fmt(medianvalue(b,:total_iterations))) / $(fmt(maxvalue(b,:total_iterations)))",
                      sum(available(b,:early_stops)),"$(sum(available(b,:continuation_steps))) / $(sum(available(b,:rejected_substeps)))")
            end
        end
        println(io,"\n## Stress-4 derivative verification\n")
        println(io,"| Algorithm | Smooth / degenerate boundary / failed solve | Max cond_Fx | Max normalized difference from matching-topology reference |")
        println(io,"|---|---:|---:|---:|")
        for (backend,_) in BACKENDS4B2
            subset=filter(r->r.family=="Stress-4" && r.solver==backend,stress)
            smooth=count(r->r.certificate in (:smooth,:reduced_smooth),subset)
            boundary=count(r->r.certificate===:degenerate_boundary,subset)
            failed=count(r->r.certificate===:solve_failed,subset)
            compared=filter(r->!ismissing(r.derivative_reference) && r.derivative_reference!=backend,subset)
            mdrow(io,backend,"$smooth / $boundary / $failed",maxvalue(subset,:cond_Fx),maxvalue(compared,:max_normalized_derivative_delta))
        end
        println(io,"\nJulia ",VERSION,", ",Threads.nthreads()," threads, BLAS ",BLAS.get_num_threads(),
                " threads. Compare timings within this run only.")
        for dir in (ARCHIVE_FIRST,ARCHIVE_SECOND)
            println(io,"- `",replace(relpath(joinpath(dir,"cases.json"),ROOT),'\\'=>'/'),"` `",
                    digest(joinpath(dir,"cases.json")),"`")
        end
    end
end

function main4b2()
    check_environment()
    official=vcat(first_batch(),second_batch())
    @assert length(official)==205 && length(unique(case_key.(official)))==192
    for p in (first(official),official[12],official[147]), (name,solver) in BACKENDS4B2
        output_row(p,name,trial4b2(p,solver;info=name=="adaptive" ? AdaptiveDiagnostics() : nothing))
    end
    search4b2(official;deduplicate=true,progress=false)
    a=search4b2(official;deduplicate=true)
    if ARGS==["--official"]
        for r in a
            r.solver=="adaptive" && r.counted && (r.path!==:primary_fast || !r.converged) && println(r)
        end
        return
    end
    seed,trace,band=seed_perturbations(official),trace_metals(),transition_band()
    sample=derivative_sample(official,seed,trace,band)
    for family in (seed,trace,band,sample)
        search4b2(family;derivatives=family===sample,progress=false)
    end
    b=vcat(search4b2(seed),search4b2(trace),search4b2(band),
           search4b2(sample;derivatives=true))
    warm=profile4b2(1000)
    output=mkpath(joinpath(BENCHMARK_OUTPUT,"solver_arena"))
    write_csv(joinpath(output,"results_4b2_comparison.csv"),vcat(a,b,warm))
    report4b2(joinpath(output,"REPORT_4B2.md"),a,b,warm)
end

if abspath(PROGRAM_FILE)==@__FILE__
    main4b2()
end
