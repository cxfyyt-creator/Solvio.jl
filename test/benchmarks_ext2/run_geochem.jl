using GeoChem, JSON3, LinearAlgebra

safe(x::Real) = isfinite(x) ? x : nothing
label(s) = replace(s,"(+"=>"(")
parentlabel(s) = first(split(s,'('))
asdict(x) = Dict{String,Float64}(string(k)=>v for (k,v) in pairs(x))

function inventory(sys,v,n)
    return (; b=sys.elem_matrix*v+sys.phase_elem*n, O=dot(sys.species_o,v)+dot(sys.phase_o,n),
             q=dot(sys.species_q,v)+dot(sys.phase_q,n), Q=dot(sys.species_charge,v))
end

function totals(sys, v, water, data)
    aq = sys.elem_matrix * v
    for (i,e) in enumerate(sys.elements)
        data["total:" * label(e)] = safe(aq[i]/water)
    end
    for e in unique(parentlabel.(sys.elements))
        data["total:" * e] = safe(sum(aq[i] for i in eachindex(aq) if parentlabel(sys.elements[i])==e)/water)
    end
end

function observe(r)
    sys,p = r.system,r.problem
    ws=EquilibriumWorkspace(sys)
    state=evaluate_state!(ws,r.x,p,sys,r.layout)
    ns = [p.phase_active_mask[j] ? r.x[k] : 0. for (j,k) in enumerate(r.layout.pp)]
    d=Dict{String,Any}("W"=>safe(r.mass_water),"pH"=>safe(r.pH),"pe"=>r.pe_final,
                       "I"=>safe(r.ionic_strength),"aw"=>safe(r.water_activity),
                       "H_mol"=>safe(dot(sys.species_h,r.moles)),"O_mol"=>safe(dot(sys.species_o,r.moles)),
                       "charge_mol"=>safe(dot(sys.species_charge,r.moles)))
    for (i,s) in enumerate(sys.species_names)
        d["m:"*s]=safe(r.molality[i])
        d["la:"*s]=safe(ws.log10_a[i])
    end
    for (i,s) in enumerate(sys.phase_names)
        d["si:"*s]=safe(r.phase_si[i])
        d["n:"*s]=safe(r.phase_moles[i])
        d["lk_phase:"*s]=safe(ws.phase_logk[i])
    end
    totals(sys,r.moles,r.mass_water,d)
    if (i=phase_index(sys,"CO2(g)")) !== nothing && p.phase_active_mask[i]
        t,pc,w=sys.phase_pr[i]
        if t>0 && pc>0
            d["phi"]=safe(pr_pure_fugacity_coeff(t,pc,w,p.tc+273.15,10^p.si_inputs[i]))
        end
    end
    got=inventory(sys,r.moles,ns)
    parts=(element=safe(maximum(abs,got.b-p.b_elements;init=0.0)),O=safe(got.O-p.B_O),
           H_minus_2O=safe(got.q-p.B_H2O),charge=safe(got.Q-p.Q_target),
           H_minus_2O_enforced=r.layout.mh!=0 && !r.layout.fixed[r.layout.mh])
    return (; values=d, converged=r.converged, infeasible=r.infeasible,reason=r.infeasible_reason,
            iterations=r.iterations,residual=safe(r.max_scaled_residual),pe_status=r.pe_status,
            pe_iterate=r.layout.mh==0 ? nothing : safe(-r.x[r.layout.mh]),
            pe_error_bound=safe(r.pe_err_bound), balance=parts, species=sys.species_names,
            phases=sys.phase_names, phase_status=r.phase_status,
            moiety=(B_O=p.B_O,B_H2O=p.B_H2O,Q=p.Q_target,b_elements=p.b_elements),
            x=safe.(r.x))
end

phase_specs(cfg) = Dict(string(k)=>(Float64(v[1]),Float64(v[2])) for (k,v) in pairs(cfg.phases))

function initial_condition(db, cfg; split_redox=false)
    values=asdict(cfg.initial)
    oxygen=pop!(values,"O(0)",0.)/2
    sys=compile_system(db; elements=sort!(collect(keys(values))),redox_mode=split_redox ? :fixed : :nonredox)
    r=speciate(sys,values;tc=cfg.tc,patm=cfg.patm,pH=cfg.pH,pe=cfg.pe)
    return r, oxygen
end

function input_and_stock(case, item)
    cfg=item.config
    db=load_database(Symbol(case.database))
    redox=case.mode=="path"
    initial, oxygen=initial_condition(db,cfg; split_redox=redox)
    labels=collect(initial.system.elements)
    if case.group=="ext10"
        push!(labels,"Na")
    elseif case.group=="ext06" && "Cl" ∉ labels
        push!(labels,"Cl")
    end
    sys=compile_system(db;elements=sort!(unique(labels)),phases=String.(case.phases),
                       redox_mode=redox ? :free : :nonredox)
    b=zeros(nelements(sys))
    for (e,amount) in zip(initial.system.elements,initial.problem.b_elements)
        b[GeoChem._pool_index(sys,e)]+=amount
    end
    # Initial O(0) is an independently specified stock. Match the same absolute O2
    # inventory when transferring the split-valence initial water to the reactive system.
    o2=species_index(initial.system,"O2")
    delta=oxygen-(o2===nothing ? 0. : initial.moles[o2])
    base=ExtensiveProblem(sys;tc=cfg.tc,patm=cfg.patm,b_elements=b,B_O=initial.problem.B_O+2delta,
                          B_H2O=initial.problem.B_H2O-4delta,Q_target=initial.problem.Q_target,
                          pe_prescribed=cfg.pe,pH_prescribed=cfg.pH,redox_supported=redox,
                          phase_active_mask=falses(nphases(sys)))
    return initial,sys,with_phases(base,sys,phase_specs(cfg)),delta
end

function initial_point(obs, oxygen_delta, cfg)
    # Preserve the initial modeled O2 observable separately from the stock transfer.
    return merge(obs,(; initial_O2_stock_molkg=get(asdict(cfg.initial),"O(0)",0.)/2,
                           initial_O2_stock_adjustment_mol=oxygen_delta))
end

function failure_row(err)
    return (; converged=false,infeasible=false,reason=sprint(showerror,err),stage="exception",
              backtrace=sprint(showerror,err,catch_backtrace()))
end

function model_checks(sys,item,result)
    ref,cfg=item.reference,item.config
    logk=zeros(nphases(sys)); lowp=similar(logk)
    calc_phase_logk!(logk,sys,cfg.tc,cfg.patm;I=ref.I)
    calc_phase_logk!(lowp,sys,cfg.tc,1.;I=ref.I)
    out=Dict{String,Any}("lk_ref_I"=>Dict(s=>safe(logk[i]) for (i,s) in enumerate(sys.phase_names)),
                         "lk_1atm_ref_I"=>Dict(s=>safe(lowp[i]) for (i,s) in enumerate(sys.phase_names)))
    if sys.pitzer_mode
        m=zeros(nspecies(sys)); gamma=similar(m)
        for i in sys.solutes
            name=sys.species_names[i]
            haskey(ref,Symbol("m:"*name)) || return out
            v=ref[Symbol("m:"*name)]
            m[i]=v==1e-99 ? 0. : v
        end
        out["aw_ref_m"]=calc_pitzer_activity!(gamma,sys,m,cfg.tc,cfg.patm,PitzerScratch(sys))
        out["gamma_deltas_ref_m"]=Dict(sys.species_names[i]=>safe(gamma[i]-
            (ref[Symbol("la:"*sys.species_names[i])]-log10(m[i]))) for i in sys.solutes if m[i]>1e-20)
        if result.converged && (result.water_activity>1. || abs(result.ionic_strength-ref.I)>1e-3)
            l=result.layout
            x=copy(result.x)
            for (e,k) in enumerate(l.mb)
                key=Symbol("la:"*sys.species_names[e+2])
                val=get(ref,key,nothing)
                val===nothing || val < -99 || (x[k]=val)
            end
            x[l.cb]=-ref.pH; x[l.ah2o]=log10(ref.aw); x[l.mh2o]=log10(ref.W); x[l.mu]=ref.I
            for (i,k) in enumerate(l.pp)
                x[k]=ref[Symbol("n:"*sys.phase_names[i])]
            end
            for (j,i) in enumerate(sys.solutes)
                x[l.lg[j]]=gamma[i]
            end
            other=equilibrate(sys,result.problem;x0=x)
            out["reference_seed_diagnostic"]=(converged=other.converged, iterations=other.iterations,
                I=safe(other.ionic_strength),W=safe(other.mass_water),aw=safe(other.water_activity),
                pH=safe(other.pH),reason=other.infeasible_reason,residual=safe(other.max_scaled_residual),
                phases=Dict(s=>safe(other.phase_moles[i]) for (i,s) in enumerate(sys.phase_names)))
        end
    end
    return out
end

function run_grid(case)
    rows=NamedTuple[]; solutions=Dict{Tuple{String,Int,String},EquilibriumResult}()
    for item in case.points
        row=try
            elapsed=@elapsed begin
                initial,sys,p,delta=input_and_stock(case,item)
                result=equilibrate(sys,p)
            end
            solutions[(case.id,item.index,"cold")]=result
            result.converged || trace_failure(case.id,item.index,"cold",sys,p,nothing)
            (; observe(result)...,elapsed_s=elapsed, mode="cold",index=item.index,
                initial_geo=initial_point(observe(initial),delta,item.config), checks=model_checks(sys,item,result))
        catch err
            (; failure_row(err)...,mode="cold",index=item.index)
        end
        push!(rows,row)
    end
    return rows,solutions
end

function path_rows(case,mode)
    rows=NamedTuple[]; solutions=Dict{Tuple{String,Int,String},EquilibriumResult}()
    origin=first(case.points)
    initial,sys,stock,delta=input_and_stock(case,origin)
    push!(rows,(; initial_point(observe(initial),delta,origin.config)...,
                  mode,index=0, elapsed_s=0.,seed_step=nothing))
    seed=nothing; seed_step=nothing
    for item in case.points[2:end]
        used_step=seed_step
        row=try
            elapsed=@elapsed begin
                p=add_reaction(stock,sys,item.reaction=>item.dose)
                if seed!==nothing
                    source=GeoChem._next_seed(seed)
                    p=GeoChem._rebuild_problem(sys,p;phase_start=source.amounts,
                       mass_water_prescribed=source.water,pH_prescribed=source.pH,pe_prescribed=source.pe)
                end
                x0=seed===nothing ? nothing : seed.x
                result=equilibrate(sys,p;x0)
            end
            if result.converged && mode=="warm"
                seed=result; seed_step=item.index
            end
            solutions[(case.id,item.index,mode)]=result
            result.converged || trace_failure(case.id,item.index,mode,sys,p,x0)
            (; observe(result)...,elapsed_s=elapsed,mode,index=item.index,seed_step=used_step,
               checks=model_checks(sys,item,result))
        catch err
            (; failure_row(err)...,mode,index=item.index,seed_step=used_step)
        end
        push!(rows,row)
    end
    return rows,solutions
end

include("trace.jl")
include("sensitivity_check.jl")

function run_all(dir)
    cases=JSON3.read(read(joinpath(dir,"cases.json"),String))
    reports=Dict{String,Any}()
    answers=Dict{Tuple{String,Int,String},EquilibriumResult}()
    BLAS.set_num_threads(1)
    for case in cases
        recorded=try
            duration=@elapsed if case.mode=="grid"
                rows,results=run_grid(case)
                merge!(answers,results)
            else
                rows=NamedTuple[]
                for mode in (case.group=="ext09" ? ("warm","cold") : ("cold",))
                    partial,results=path_rows(case,mode)
                    append!(rows,partial); merge!(answers,results)
                end
            end
            (; rows,wall_s=duration)
        catch err
            (; rows=[],failure_row(err)...)
        end
        reports[case.id]=recorded
        println(case.id," GeoChem ",count(r->r.converged,recorded.rows),"/",length(recorded.rows))
        for pt in recorded.rows
            pt.converged || println("  ",pt.mode," step ",pt.index," ",pt.reason)
        end
        haskey(recorded,:reason) && println(recorded.reason)
        flush(stdout)
        open(joinpath(dir,"geochem.json"),"w") do f
            JSON3.pretty(f,(; julia=string(VERSION),threads=Threads.nthreads(),blas_threads=BLAS.get_num_threads(),
                            solver=string(LMANCPSolver()),cases=reports))
        end
    end
    # Separate recovery diagnostic. It does not replace the requested Ext-10 cold results.
    target=only(c for c in cases if c.id=="ext10_60")
    recovery=try
        rows,recovery_results=path_rows(target,"warm")
        merge!(answers,recovery_results)
        (; rows)
    catch err
        failure_row(err)
    end
    open(joinpath(dir,"ext10_warm_diagnostic.json"),"w") do f
        JSON3.pretty(f,recovery)
    end
    open(joinpath(dir,"failure_traces.json"),"w") do f
        JSON3.pretty(f, AUDIT_TRACES)
    end
    open(joinpath(dir,"sensitivity.json"),"w") do f
        JSON3.pretty(f, sample_sensitivities(cases,answers))
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==1 || error("run_geochem.jl RUN_DIR")
    run_all(only(ARGS))
end
