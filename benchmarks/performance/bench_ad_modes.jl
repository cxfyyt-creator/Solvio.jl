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
        println(io,"# 三种平衡导数方法\n")
        println(io,"相同的广延参数包含温度、压力、元素、氧、H−2O、电荷及相目标。观测量包含水质量、pH、离子强度、水活度、可认证 pe、水相物种及相量和 SI。\n")
        println(io,"256 位中心差分在同一中心点保持微小残差偏置，并用独立差分雅可比重求局部平衡。穿透 AD 从共用中心坐标起步，直接对四步泛型 Newton（含嵌套 ForwardDiff 雅可比）求导。中心 FD 为双侧 Float64 非线性重求，跨越切换点的列仍计入误差。")
        println(io,"Fe 欠定场景中，穿透 AD 故意保留自由 pe 坐标，中心 FD 与 BigFloat 参考固定退化规范，只对可比较的观测量计误差。所有模式均先预热，再测 5 次中位时间和分配。\n")
        println(io,"| 场景 | 方法 | 最大误差 | 最大归一化差 | μs | Bytes | 耗时 / 隐式 | 有限列 | 跨相列 | FD h/10 归一化差 | 状态 |")
        println(io,"|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|")
        for r in rows
            mdrow(io,replace(r.case,'|'=>' '),r.method,r.max_abs_error,r.max_normalized_error,r.time_us,
                  r.bytes,r.relative_to_implicit,"$(r.valid_columns)/$(r.columns)",r.branch_crossings,r.fd_h_over_10_normalized,r.status)
        end
        println(io,"\n归一化误差以 max(1, 参考导数绝对值) 缩放。独立复跑 h/10 检查步长敏感性，该复跑不计入耗时。缺失项表示无有限导数可比较。边界两侧的 BigFloat 结果是各自根的局部斜率。")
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
