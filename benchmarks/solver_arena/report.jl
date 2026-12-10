# Translate historical failure reasons at the reporting boundary.
const LEGACY_BENCHMARK_REASONS = Dict(
    "\u8d85\u8fc7\u8fed\u4ee3\u4e0a\u9650" => "maximum iterations exceeded",
    "\u6c34\u6d3b\u5ea6\u8d85\u51fa\u70ed\u529b\u5b66\u53ef\u884c\u57df" => "water activity outside feasible thermodynamic domain",
    "\u975e\u6709\u9650\u6b8b\u5dee\u96c5\u53ef\u6bd4" => "nonfinite residual Jacobian",
    "\u7ebf\u641c\u7d22\u65e0\u6cd5\u964d\u4f4e\u6b8b\u5dee" => "line search failed to decrease residual",
    "\u521d\u503c\u8d85\u51fa\u53ef\u884c\u57df" => "initial guess outside the feasible domain",
    "\u521d\u59cb pe \u4e0d\u53ef\u89c2\u6d4b" => "initial pe is unobservable",
    "\u81ea\u9002\u5e94\u65e9\u505c" => "adaptive early stop",
    "\u7ea6\u5316 pe \u7cfb\u7edf\u672a\u901a\u8fc7\u629b\u5149" => "reduced pe system failed polishing",
    "\u6c34\u8d28\u91cf\u6216\u6c27\u5e93\u5b58\u8d85\u51fa\u53ef\u884c\u57df" => "water mass or oxygen inventory outside feasible domain",
    "\u5143\u7d20\u5e93\u5b58\u5fc5\u987b\u6709\u9650\u4e14\u975e\u8d1f" => "element inventories must be finite and nonnegative",
)

benchmark_reason(reason) = get(LEGACY_BENCHMARK_REASONS, reason, reason)


function csv_field(x)
    ismissing(x) && return ""
    x isa AbstractFloat && !isfinite(x) && return ""
    s = string(x)
    return occursin(r"[,\r\n\"]",s) ? "\""*replace(s,"\""=>"\"\"")*"\"" : s
end

function write_csv(path,rows)
    columns = unique(k for row in rows for k in keys(row))
    open(path,"w") do io
        println(io,join(columns,","))
        for row in rows
            println(io,join((csv_field(get(row,k,missing)) for k in columns),","))
        end
    end
end

fmt(x::Missing) = "—"
fmt(x::AbstractFloat) = string(round(x;sigdigits=5))
fmt(x) = string(x)
available(rows,k) = collect(skipmissing(r[k] for r in rows))
maxvalue(rows,k) = isempty(available(rows,k)) ? missing : maximum(available(rows,k))
maxabsvalue(rows,k) = isempty(available(rows,k)) ? missing : maximum(abs,available(rows,k))
medianvalue(rows,k) = isempty(available(rows,k)) ? missing : median(available(rows,k))
digest(path) = bytes2hex(open(sha256,path))
mdrow(io,cells...) = println(io,"| ",join(fmt.(cells)," | ")," |")

function comparison(io, rows)
    println(io,"| Algorithm | Passed / cases | Failure rate | Median / max iterations | Total ms | Max balance error mol | Max ΔpH | Max Δpe | Max ΔSI |")
    println(io,"|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for (name,_) in SOLVERS
        values = filter(r->r.solver==name,rows)
        passed = filter(r->r.converged,values)
        mdrow(io,name,"$(length(passed))/$(length(values))",
              string(round(100*(1-length(passed)/length(values));digits=2),"%"),
              "$(fmt(medianvalue(passed,:iterations))) / $(fmt(maxvalue(passed,:iterations)))",
              sum(available(values,:elapsed_us))/1000,
              maxvalue(passed,:balance),maxabsvalue(passed,:delta_pH),
              maxabsvalue(passed,:delta_pe),maxvalue(passed,:delta_SI))
    end
end

function highlights(io, rows)
    groups = [
        ("Ext-04 original and dolomite variant",r->startswith(r.case,"ext04")),
        ("Ext-06 step 20",r->r.case=="ext06" && r.step==20),
        ("Ext-09",r->r.case=="ext09"),
        ("Ext-10 60 °C",r->r.case=="ext10_60"),
        ("Ext-10 60 °C steps 4–8",r->r.case=="ext10_60" && r.step in 4:8)]
    println(io,"| Cases | Algorithm | Passed / cases | Median / max iterations | Final I / aw | Failed steps |")
    println(io,"|---|---|---:|---:|---:|---|")
    for (title,select) in groups,(name,_) in SOLVERS
        a = filter(r->select(r) && r.solver==name,rows)
        passed = filter(r->r.converged,a)
        point=length(a)==1 ? "$(fmt(only(a).I)) / $(fmt(only(a).aw))" : "—"
        failed = ["$(r.case)/$(r.step)" for r in a if !r.converged]
        failures = isempty(failed) ? "—" : join(failed,", ")
        mdrow(io,title,name,"$(length(passed))/$(length(a))",
              "$(fmt(medianvalue(passed,:iterations))) / $(fmt(maxvalue(passed,:iterations)))",point,failures)
    end
end

function failure_clusters(io,rows)
    println(io,"| Test family | Case | Algorithm | Final reason | Count | Median iterations | Median last step | Median final residual |")
    println(io,"|---|---|---|---|---:|---:|---:|---:|")
    failed=filter(r->!r.converged,rows)
    key(r)=(r.family,r.case,r.solver,r.reason)
    for k in sort!(unique(key.(failed)))
        a=filter(r->key(r)==k,failed)
        mdrow(io,k...,length(a),medianvalue(a,:iterations),medianvalue(a,:last_step),medianvalue(a,:residual))
    end
end

function stress_details(io,stress)
    println(io,"| Algorithm | Stress-1 largest perturbation | Stress-2 max relative trace balance error | Stress-3 exact undersaturated-phase zeros | Stress-3 max undersaturated phase amount mol | Stress-3 median / max phase switches |")
    println(io,"|---|---:|---:|---:|---:|---:|")
    for (name,_) in SOLVERS
        a=filter(r->r.solver==name && r.family=="Stress-1" && r.level==1.,stress)
        b=filter(r->r.solver==name && r.family=="Stress-2" && r.converged,stress)
        c=filter(r->r.solver==name && r.family=="Stress-3" && r.converged,stress)
        mdrow(io,name,"$(count(r->r.converged,a))/$(length(a))",maxvalue(b,:trace_relative),
              "$(sum(available(c,:n_exact_zero)))/$(sum(available(c,:n_depleted)))",maxvalue(c,:max_depleted_mol),
              "$(fmt(medianvalue(c,:phase_switches))) / $(fmt(maxvalue(c,:phase_switches)))" )
    end
    println(io)
    println(io,"An enabled phase is undersaturated if its SI is offset from the target is below −1e-8. Relative trace balance error is measured only for independent balance rows with elemental inventories at most 2.1e-10 mol.")
    println(io)
    println(io,"| Algorithm | Differentiability certificate counts | Max cond_Fx | Comparisons on matching topology | Max absolute derivative difference | Max normalized derivative difference |")
    println(io,"|---|---|---:|---:|---:|---:|")
    for (name,_) in SOLVERS
        s=filter(r->r.solver==name && r.family=="Stress-4",stress)
        statuses=sort!(unique([r.certificate for r in s]))
        compared=filter(r->!ismissing(r.max_derivative_delta) && r.derivative_reference!=r.solver,s)
        mdrow(io,name,join(("$c=$(count(r->r.certificate===c,s))" for c in statuses),", "),
              maxvalue(s,:cond_Fx),length(compared),maxvalue(compared,:max_derivative_delta),
              maxvalue(compared,:max_normalized_derivative_delta))
    end
    println(io)
    println(io,"The first smooth certificate at each point serves as the reference. Comparisons require matching pe status, phase certificates, and finite parameter matrices. Differences are divided by max(1, absolute derivative magnitudes from both results).")
end

function routing(io,rows)
    println(io,"## Phase 4B-2 solver-switch candidates")
    println(io)
    stalled(r) = !r.converged && (occursin("line search",benchmark_reason(r.reason)) || occursin("iterations exceeded",benchmark_reason(r.reason)))
    index = Dict((r.family,r.case,r.step,r.description,r.level,r.solver)=>r for r in rows)
    key(r,a)=(r.family,r.case,r.step,r.description,r.level,a)
    for (src,dst) in (("fb","min"),("fb","xlma"),("min","fb"),("xlma","fb"))
        failures=filter(r->r.solver==src && stalled(r),rows)
        rescued=filter(r->haskey(index,key(r,dst)) && index[key(r,dst)].converged,failures)
        med=medianvalue(failures,:last_step)
        println(io,"- `",src,"` had ",length(failures)," line-search or iteration-limit cases, with median final accepted step ",
                fmt(med),". Independently switching the same points to `",dst,"` passed ",length(rescued)," cases.")
    end
    println(io,"- Record consecutive step reductions and residual decrease rates together, then validate live switching. For phase-free systems, xLMA uses the shared aqueous Newton solver. Near a phase boundary, check SI, exact zeroing, and certificate classification first. Report derivatives at degenerate boundaries separately.")
end

function write_report(path,official,stress)
    rows = filter(r->r.counted,official)
    open(path,"w") do io
        println(io,"# GeoChem phase 4B-1 solver arena")
        println(io)
        println(io,"The two PHREEQC 3.8.6-17100 archives contain 205 case records. The 13 warm-start Ext-09 records share their inputs and reference values with cold starts. The CSV retains those mappings. Duplicate rows marked `counted=false` are excluded from timings. The statistics cover 192 independent cold-start cases.")
        println(io,"The three backends share the compiled system, absolute inventories, and physical acceptance criteria. A single warmed solve includes internal restarts and free pe trials. Independent physical verification is excluded. Iteration counts are from the final accepted attempt. The final accepted step and scaled residual are reported separately for failures. NCP uses a row-equilibrated residual norm. For xLMA failures the norm includes barrier complementarity. Phase switches count iterates crossing equality of scaled phase amount and undersaturation.")
        println(io)
        println(io,"## Official cases")
        println(io)
        comparison(io,rows)
        println(io)
        println(io,"Counts across all 205 original archive records, including duplicate mappings")
        for (name,_) in SOLVERS
            println(io,"\n- `",name,"` ",count(r->r.solver==name && r.converged,official),"/205")
        end
        println(io)
        highlights(io,rows)
        println(io)
        println(io,"## Numerical stress tests")
        for family in ("Stress-1","Stress-2","Stress-3","Stress-4")
            println(io,"\n### ",family,"\n")
            comparison(io,filter(r->r.family==family,stress))
        end
        println(io)
        stress_details(io,stress)
        println(io,"\n## Failure clusters\n")
        println(io,"Stagnation is characterized by the last accepted step, returned iteration count, and residual. Iteration limits and rejected line-search steps are observed outcomes. The final state alone cannot identify the full iteration trajectory.")
        println(io)
        failure_clusters(io,vcat(rows,stress))
        println(io)
        routing(io,vcat(rows,filter(r->r.family!="Stress-4",stress)))
        println(io,"\n## Reproduction\n")
        println(io,"- Julia ",VERSION,", ",Threads.nthreads()," threads, BLAS ",BLAS.get_num_threads()," threads, ",BLAS.get_config(),".")
        safe_directory = "safe.directory="*replace(ROOT,'\\'=>'/')
        git = Cmd(["git","-C",ROOT,"-c",safe_directory,"-c","core.excludesFile="])
        println(io,"- Git HEAD at runtime `",strip(read(`$git rev-parse HEAD`,String)),
                "`. SHA-256 hashes identify the working tree and archives used for validation.")
        println(io,"- Common settings: max_iter=80, tol=1e-11, ncp_scale=1, pe_error_tol=1e-4. xLMA uses an initial barrier of 1e-4, a floor of 1e-15, and a fraction-to-the-boundary coefficient of 0.995.")
        println(io,"- Method reference: [Leal et al. (2016)](https://geg.ethz.ch/publications/computational-methods-for-reactive-transport-model).")
        for file in vcat([joinpath(dir,f) for dir in (ARCHIVE_FIRST,ARCHIVE_SECOND) for f in INPUT_FILES],
                         [joinpath(ROOT,f) for f in ("Manifest-v1.12.toml","src/residual.jl","src/solver.jl","src/solver_xlma.jl")],
                         [joinpath(@__DIR__,f) for f in ("inputs.jl","run_arena_4b1.jl","report.jl")])
            println(io,"- `",replace(relpath(file,ROOT),'\\'=>'/'),"` `",digest(file),"`")
        end
    end
end
