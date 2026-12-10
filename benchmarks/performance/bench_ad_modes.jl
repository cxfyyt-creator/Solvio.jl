include(joinpath(@__DIR__,"..","solver_arena","run_arena_4b1.jl"))
include(joinpath(ROOT,"test","phase4a_helpers.jl"))
using ForwardDiff

const AD_REPLICS=5
const AD_NEWTON_STEPS=4

function critical_gypsum()
    sys=compile_system(load_database(:phreeqc);elements=["Ca","S(6)"],phases=["Gypsum"],redox_mode=:free)
    base=speciate(sys,Dict{String,Float64}();pe=4.)
    dissolved(n)=equilibrate(sys,add_reaction(base,sys,"CaSO4:2H2O"=>n))
    lo,hi=.015,.0165
    for _ in 1:40
        mid=(lo+hi)/2
        if only(dissolved(mid).phase_si)>0
            hi=mid
        else
            lo=mid
        end
    end
    onset=(lo+hi)/2
    return [begin
        p=with_phases(base,sys,Dict("Gypsum"=>(0.,onset+delta)))
        r=equilibrate(sys,p;x0=dissolved(min(onset+delta,onset)).x,solver=AdaptiveEquilibriumSolver())
        (;id,sys,p,r,unreduced=false)
    end for (id,delta) in (("4a|gypsum-below",-1e-9),("4b|gypsum-above",1e-9))]
end

function ad_scenarios()
    first=[begin
        sys,r=phase4a_mineral_case(label)
        (;id,sys,p=r.problem,r,unreduced=false)
    end for (id,label) in (("1|gypsum-anhydrite",:gypsum),("2|calcite-CO2-PR",:calcite))]
    sys=compile_system(load_database(:pitzer);elements=["Na","Cl","Ca","S(6)"],phases=["Gypsum","Anhydrite"])
    water=speciate(sys,Dict("Na"=>3.,"Cl"=>3.,"Ca"=>.012,"S(6)"=>.012);tc=25.,patm=50.)
    p=with_phases(water,sys,Dict("Gypsum"=>(0.,.06),"Anhydrite"=>(0.,0.)))
    r=equilibrate(sys,p;solver=AdaptiveEquilibriumSolver())
    push!(first,(;id="3|Pitzer-3m",sys,p,r,unreduced=false))
    append!(first,critical_gypsum())
    sys=phase4a_iron_system()
    r=phase4a_iron_case(sys,1e-10)
    push!(first,(;id="5|Fe-dilute-full-pe",sys,p=r.problem,r,unreduced=true))
    all(c->c.r.converged,first) || error("AD scenario equilibrium did not converge")
    return first
end

function value_outputs(sys,p,x,l,extract_pe)
    w=EquilibriumWorkspace(sys,eltype(x))
    v=evaluate_state!(w,x,p,sys,l)
    y=[v.water,-x[l.cb],v.strength,v.aw]
    extract_pe && push!(y,-x[l.mh])
    return vcat(y,w.molality,v.water.*w.molality,x[l.pp],w.phase_si)
end

function fixed_newton(sys,p,l,x0)
    x=eltype(p.b_elements).(x0)
    function f!(r,z)
        return residual!(r,z,p,sys,l,EquilibriumWorkspace(sys,eltype(z)))
    end
    r=similar(x)
    # Fixed iteration count gives AD a numerical program to differentiate,
    # even when the supplied primal centre already satisfies the stopping test.
    for _ in 1:AD_NEWTON_STEPS
        f!(r,x)
        J=ForwardDiff.jacobian(f!,r,x)
        x -= J \ r
    end
    return x
end

function unrolled(c,map,u)
    sys,r=c.sys,c.r
    p=c.p
    layout=c.unreduced ? CoordinateLayout(sys,p;freeze_pe=false) : r.layout
    report_pe=r.pe_status===:identified
    function mapping(v)
        q=phase4a_perturbation(sys,p,map,v)
        x=fixed_newton(sys,q,layout,r.x)
        value_outputs(sys,q,x,layout,report_pe)
    end
    # Check the primal branch independently; computed tangents remain visible
    # for diagnostic cases even if the derivative is unreliable.
    primal=fixed_newton(sys,p,layout,r.x)
    check=physical_convergence_check(primal,p,sys,layout,EquilibriumWorkspace(sys))
    displacement=maximum(abs,primal-r.x)
    J=ForwardDiff.jacobian(mapping,u)
    return (;matrix=J,invalid_columns=count(j->!all(isfinite,view(J,:,j)),axes(J,2)),
             branch_crossings=0,status=check ? "finite-program" : "primal-check-failed",
             displacement)
end

function finite_difference(c,map,u;factor=1.0)
    sys,r=c.sys,c.r
    n=length(u)
    pe=r.pe_status===:identified
    values=fill(NaN,length(phase4a_observations(r;report_pe=pe)),n)
    crosses=0
    for j in 1:n
        h=j in (1,2) ? 1e-3 : j in map.si_targets ? 1e-5 :
          j==map.B_O ? 1e-8 : max(1e-9,abs(u[j])*1e-8)
        if j in map.b_elements && u[j]>0
            h=min(h,0.02u[j])
        end
        h *= factor
        a,b=copy(u),copy(u)
        a[j]-=h
        b[j]+=h
        function perturbed(v)
            p=phase4a_perturbation(sys,c.p,map,v)
            if r.pe_status===:unresolved
                p=GeoChem._rebuild_problem(sys,p;freeze_pe=true,pe_prescribed=-r.x[r.layout.mh])
            end
            return equilibrate(sys,p;x0=r.x,solver=LMANCPSolver())
        end
        first,last=perturbed(a),perturbed(b)
        first.converged && last.converged || continue
        pe && (first.pe_final===nothing || last.pe_final===nothing) && continue
        crosses += first.phase_status!=last.phase_status
        values[:,j]=(phase4a_observations(last;report_pe=pe)-phase4a_observations(first;report_pe=pe))/(2h)
    end
    return (;matrix=values,invalid_columns=count(j->!all(isfinite,view(values,:,j)),axes(values,2)),
             branch_crossings=crosses,status=crosses>0 ? "phase-branch-crossed" : "central",displacement=missing)
end

function implicit_mode(c)
    s=implicit_sensitivity(c.sys,c.r;include_Q_target=true,include_si_targets=true)
    d=phase4a_sensitivity_matrix(s;report_pe=c.r.pe_status===:identified)
    return (;matrix=d,invalid_columns=count(j->!all(isfinite,view(d,:,j)),axes(d,2)),
             branch_crossings=0,status=string(s.certificate.status),displacement=missing)
end

function timed_mode(f)
    function execute()
        try
            return f()
        catch err
            (err isa SingularException || err isa DomainError || err isa OverflowError ||
             err isa LinearAlgebra.LAPACKException) || rethrow()
            return (;matrix=nothing,invalid_columns=missing,branch_crossings=missing,
                     status=sprint(showerror,err),displacement=missing)
        end
    end
    execute()
    runs=[@timed execute() for _ in 1:AD_REPLICS]
    return (;value=first(runs).value,us=1e6median(getproperty.(runs,:time)),
             bytes=median(getproperty.(runs,:bytes)),samples=join(1e6.*getproperty.(runs,:time),";"))
end

function assess(c)
    map=SensitivityParamMap(c.sys;include_Q_target=true,include_si_targets=true)
    u=GeoChem._pack_sensitivity_parameters!(zeros(length(map)),c.r.problem,map)
    ref=phase4a_high_precision_difference(c.sys,c.r,map)
    methods=(("implicit",()->implicit_mode(c)),("unrolled",()->unrolled(c,map,u)),
             ("central_fd",()->finite_difference(c,map,u)))
    timed=[timed_mode(f) for (_,f) in methods]
    smaller=finite_difference(c,map,u;factor=0.1)
    cols=findall(vec(all(isfinite,smaller.matrix;dims=1)))
    refined_error=isempty(cols) ? missing : maximum(abs.(smaller.matrix[:,cols]-ref[:,cols])./max.(1.,abs.(ref[:,cols])))
    rows=NamedTuple[]
    for ((m,_),t) in zip(methods,timed)
        a=t.value.matrix
        idx=a===nothing ? Int[] : findall(vec(all(isfinite,a;dims=1)))
        delta=isempty(idx) ? missing : maximum(abs,a[:,idx]-ref[:,idx])
        normalized=isempty(idx) ? missing : maximum(abs.(a[:,idx]-ref[:,idx])./max.(1.,abs.(ref[:,idx])))
        h=c.unreduced ? CoordinateLayout(c.sys,c.p;freeze_pe=false) : c.r.layout
        rj=similar(c.r.x)
        J=zeros(length(rj),length(rj))
        fun,config=GeoChem._jacobian_workspace(c.sys,c.p,h,c.r.x,rj)
        ForwardDiff.jacobian!(J,fun,rj,c.r.x,config,Val(false))
        status=t.value.status
        push!(rows,(;case=c.id,method=m,time_us=t.us,bytes=t.bytes,relative_to_implicit=t.us/first(timed).us,
                     max_abs_error=delta,max_normalized_error=normalized,valid_columns=length(idx),
                     columns=length(map),status,branch_crossings=t.value.branch_crossings,
                     fd_h_over_10_normalized=m=="central_fd" ? refined_error : missing,
                     base_shift=t.value.displacement,full_unscaled_cond=cond(J),replicates_us=t.samples))
    end
    return rows
end

function report_ad(path,rows)
    open(path,"w") do io
        println(io,"# Three methods for equilibrium derivatives\n")
        println(io,"The methods use the same extensive parameters: temperature, pressure, elements, oxygen, H−2O, charge, and phase targets. Observables include water mass, pH, ionic strength, water activity, certifiable pe, aqueous species, phase amounts, and SI.\n")
        println(io,"The 256-bit reference recomputes local equilibrium with an independent finite-difference Jacobian while holding the small central residual fixed. Unrolled AD differentiates through four generic Newton steps from the same center, using nested ForwardDiff for Jacobians. Central FD recomputes nonlinear equilibrium on both sides in Float64 and includes columns that cross a phase boundary in the error.")
        println(io,"In the dilute Fe case with unidentifiable pe, unrolled AD retains the free pe coordinate. Central FD and the BigFloat reference fix the degenerate gauge and compare only identifiable observables. Each method is warmed up before five timing and allocation measurements. The table reports medians.\n")
        println(io,"| Scenario | Method | Max error | Max normalized difference | μs | Bytes | Time / implicit | Finite columns | Phase-crossing columns | FD h/10 normalized difference | Status |")
        println(io,"|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|")
        for r in rows
            mdrow(io,replace(r.case,'|'=>' '),r.method,r.max_abs_error,r.max_normalized_error,r.time_us,
                  r.bytes,r.relative_to_implicit,"$(r.valid_columns)/$(r.columns)",r.branch_crossings,r.fd_h_over_10_normalized,r.status)
        end
        println(io,"\nErrors are scaled by max(1, absolute reference derivative). An independent h/10 rerun tests step-size sensitivity and is excluded from the timings. A missing entry means no finite derivative was available to compare. BigFloat results on either side of the boundary give the local slope on that branch.")
    end
end

function main_ad()
    check_environment()
    rows=NamedTuple[]
    for c in ad_scenarios()
        println("AD ",c.id)
        flush(stdout)
        append!(rows,assess(c))
    end
    output=mkpath(joinpath(BENCHMARK_OUTPUT,"performance"))
    write_csv(joinpath(output,"results_ad_modes.csv"),rows)
    report_ad(joinpath(output,"REPORT_AD_MODES.md"),rows)
end

if abspath(PROGRAM_FILE)==@__FILE__
    main_ad()
end
