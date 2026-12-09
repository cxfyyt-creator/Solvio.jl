# Read-only diagnostic for the zero-chloride Pitzer topology at fixed initial pH.
include(joinpath(@__DIR__,"run_geochem.jl"))
function diagnose_zero_chloride(run)
    cases=JSON3.read(read(joinpath(run,"cases.json"),String))
    case=only(x for x in cases if x.id=="ext06")
    db=load_database(:pitzer)
    lines=NamedTuple[]
    BLAS.set_num_threads(1)
    for point in case.points
        cfg=point.config
        m=asdict(cfg.initial)
        haskey(m,"Cl") && continue
        try
            original,sys,stock,_=input_and_stock(case,point)
            with_cl=compile_system(db;elements=sort!(["Cl";collect(keys(m))]),redox_mode=:nonredox)
            amended=speciate(with_cl,m;tc=cfg.tc,patm=cfg.patm,pH=cfg.pH,pe=cfg.pe)
            base=amended.problem
            p=GeoChem._rebuild_problem(sys,stock;B_O=stock.B_O+base.B_O-original.problem.B_O,
                B_H2O=stock.B_H2O+base.B_H2O-original.problem.B_H2O,Q_target=base.Q_target)
            # Only the modeled initial speciation changes. The declared element amounts
            # are still the same and any old/new elemental difference is retained below.
            result=equilibrate(sys,p)
            lab="H+"
            refined=Dict(s=>v for (s,v) in zip(amended.system.elements,base.b_elements))
            difference=maximum(abs(get(refined,s,0.)-v) for (s,v) in zip(original.system.elements,original.problem.b_elements))
            push!(lines,(index=point.index,tc=cfg.tc,patm=cfg.patm,
                reference_pH=point.reference.pH,reference_initial_charge=point.initial_ref.charge_mol,
                original_initial_charge=original.problem.Q_target,amended_initial_charge=base.Q_target,
                original_initial_H=original.molality[species_index(original.system,lab)],
                amended_initial_H=amended.molality[species_index(with_cl,lab)],
                ref_initial_H=point.initial_ref[Symbol("m:H+")], max_element_change=difference,
                converged=result.converged,pH=result.pH,I=result.ionic_strength,aw=result.water_activity,
                reason=result.infeasible_reason))
        catch err
            push!(lines,(;index=point.index,tc=cfg.tc,patm=cfg.patm,failure_row(err)...))
        end
    end
    open(joinpath(run,"ext06_chloride_topology.json"),"w") do f
        JSON3.pretty(f,lines)
    end
end

function diagnose_llnl_activity(run)
    cases=JSON3.read(read(joinpath(run,"cases.json"),String))
    case=only(x for x in cases if x.id=="ext08")
    rows=NamedTuple[]
    for point in case.points
        _,sys,_,_=input_and_stock(case,point)
        cfg,ref=point.config,point.reference
        gamma=zeros(nspecies(sys))
        calc_llnl_activity!(gamma,sys,ref.I,cfg.tc,cfg.patm)
        deltas=Dict{String,Float64}()
        for n in case.species
            i=species_index(sys,n)
            m=get(ref,Symbol("m:"*n),0.)
            if i!==nothing && m>1e-20
                deltas[n]=gamma[i]-(ref[Symbol("la:"*n)]-log10(m))
            end
        end
        push!(rows,(index=point.index,tc=cfg.tc,patm=cfg.patm,I=ref.I,
                    max_log_gamma_difference=maximum(abs,values(deltas);init=0.),by_species=deltas))
    end
    open(joinpath(run,"ext08_activity_control.json"),"w") do f
        JSON3.pretty(f,rows)
    end
end
length(ARGS)==1 || error("diagnose_models.jl RUN_DIR")
diagnose_zero_chloride(only(ARGS))
diagnose_llnl_activity(only(ARGS))
