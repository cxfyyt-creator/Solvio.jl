module FrozenSecond
include(joinpath(@__DIR__,"..","..","test","benchmarks_ext2","run_geochem.jl"))
end

struct ArenaPoint
    family::String
    case::String
    step::Int
    archive_mode::String
    description::String
    system::CompiledSystem
    problem::ExtensiveProblem{Float64}
    reference::Dict{String,Float64}
    x0::Union{Nothing,Vector{Float64}}
    level::Float64
end

const ROOT = normpath(joinpath(@__DIR__,"..",".."))
const ARCHIVE_FIRST = joinpath(@__DIR__,"reference","phreeqc386_freeze")
const ARCHIVE_SECOND = joinpath(@__DIR__,"reference","phreeqc386_ext2_freeze")
const BENCHMARK_OUTPUT = get(ENV, "SOLVIO_BENCHMARK_OUTPUT", get(ENV,"GEOCHEM_BENCHMARK_OUTPUT",joinpath(ROOT,"benchmarks","runs")))
archived_cases(path) = JSON3.read(read(joinpath(path,"cases.json")))
numeric_fields(r) = Dict{String,Float64}(string(k)=>v for (k,v) in pairs(r) if v isa Real)
phase_specs(cfg) = Dict(String(k)=>(Float64(v[1]),Float64(v[2])) for (k,v) in pairs(cfg.phases))

function first_batch()
    output = ArenaPoint[]
    for case in archived_cases(ARCHIVE_FIRST)
        id, db = String(case.id),load_database(Symbol(case.database))
        rows = case.reference.rows
        initial = FrozenSecond.asdict(case.initial)
        labels = sort!(collect(keys(initial)))
        mode = Symbol(case.redox)
        if case.kind == "speciate"
            phases = String[]
            for phase in case.si_only
                try
                    compile_system(db;elements=labels,phases=[phase],redox_mode=:fixed)
                    push!(phases,phase)
                catch err
                    err isa ArgumentError || rethrow()
                end
            end
            sys = compile_system(db;elements=labels,phases,redox_mode=:fixed)
            base = speciate(sys,initial;pH=case.pH,pe=case.pe)
            push!(output,ArenaPoint("Official",id,0,"only","initial",sys,base.problem,
                                   numeric_fields(first(rows)),nothing,0.0))
        elseif case.kind == "pressure"
            sys = compile_system(db;elements=["C(4)"],phases=["CO2(g)"],redox_mode=:nonredox)
            for (i,(tc,patm)) in enumerate(case.pressure_cases)
                base = speciate(sys,Dict{String,Float64}();tc,patm,pH=case.pH)
                p = with_phases(base,sys,Dict("CO2(g)"=>(log10(patm),10.0)))
                push!(output,ArenaPoint("Official",id,i,"only","pressure",sys,p,
                                       numeric_fields(rows[2i]),nothing,Float64(patm)))
            end
        else
            initial_system = compile_system(db;elements=labels,redox_mode=mode === :free ? :nonredox : mode)
            base = speciate(initial_system,initial;pH=case.pH,pe=case.pe)
            push!(output,ArenaPoint("Official",id,0,"only","initial",initial_system,base.problem,
                                   numeric_fields(first(rows)),nothing,0.0))
            names = String.(case.phase_order)
            atoms = Dict{String,Float64}()
            for (formula,factor) in pairs(case.reagents), (key,count) in parse_formula_strict(String(formula))
                atoms[key] = get(atoms,key,0.0)+count*factor
            end
            if isempty(labels)
                # Pure water examples acquire element pools from their external stocks.
                stock_atoms = [e for phase in names for e in keys(parse_formula_strict(db.phases[phase].formula))]
                labels = sort!(collect(setdiff(union(stock_atoms,keys(atoms)),["H","O"])))
            end
            sys = compile_system(db;elements=labels,phases=names,redox_mode=mode)
            totals = Dict(zip(base.system.elements,base.system.elem_matrix*base.moles))
            parents = Dict{String,Float64}()
            for (name,amount) in totals
                parent = FrozenSecond.parentlabel(name)
                parents[parent] = get(parents,parent,0.0)+amount
            end
            merge!(totals,parents)
            b = [get(totals,key,0.0) for key in sys.elements]
            p0 = ExtensiveProblem(sys;b_elements=b,B_O=base.problem.B_O,B_H2O=base.problem.B_H2O,
                 Q_target=base.problem.Q_target,pH_prescribed=base.pH,mass_water_prescribed=base.mass_water,
                 pe_prescribed=case.pe,redox_supported=mode===:free,phase_active_mask=falses(nphases(sys)))
            stock = with_phases(p0,sys,phase_specs(case))
            total = 0.0
            for (i,dose) in enumerate(case.doses)
                total = case.incremental ? total+dose : dose
                p = add_reaction(stock,sys,Dict(e=>a*total for (e,a) in atoms))
                push!(output,ArenaPoint("Official",id,i,"only","independent cumulative dose",sys,p,
                                       numeric_fields(rows[i+1]),nothing,total))
            end
        end
    end
    return output
end

function second_batch()
    output = ArenaPoint[]
    for case in archived_cases(ARCHIVE_SECOND)
        initial,sys,stock = nothing,nothing,nothing
        if case.mode == "path"
            initial,sys,stock,_ = FrozenSecond.input_and_stock(case,first(case.points))
        end
        for point in case.points
            if case.mode == "grid"
                _,sys,p,_ = FrozenSecond.input_and_stock(case,point)
            elseif point.index == 0
                p = initial.problem
            else
                p = add_reaction(stock,sys,point.reaction=>point.dose)
            end
            modes = case.id == "ext09" ? ("cold","warm") : ("cold",)
            descriptor = String(point.config.label)
            dose = Float64(get(point,:dose,0.))
            for mode in modes
                push!(output,ArenaPoint("Official",case.id,point.index,mode,descriptor,p.system,p,
                                       numeric_fields(point.reference),nothing,dose))
            end
        end
    end
    return output
end

function seed_perturbations(official)
    prototypes = [only(p for p in official if (p.case,p.step)==key && p.archive_mode!="warm")
                  for key in (("ext07b",10),("ext07a",8),("ext03_ex5",6),("ext10_60",8))]
    points = ArenaPoint[]
    for pt in prototypes
        sys,p = pt.system,pt.problem
        layout = CoordinateLayout(sys,p;freeze_pe=true)
        base = Solvio._initial_coordinates(sys,p,layout,EquilibriumWorkspace(sys))
        for (i,f) in enumerate((0.125,0.25,0.5,1.0)), mask in 0:3
            x = copy(base)
            sign_ph = iszero(mask & 1) ? 1.0 : -1.0
            sign_m = iszero(mask & 2) ? 1.0 : -1.0
            x[layout.cb] += sign_ph*4f
            for e in layout.mb
                x[e] += sign_m*(isodd(e) ? 1 : -1)*6f
            end
            for (j,k) in enumerate(layout.pp)
                p.phase_active_mask[j] || continue
                x[k] = max(base[k],min(1e-7,1e-4/layout.phase_scales[j]))*10.0^(sign_m*2f)
            end
            push!(points,ArenaPoint("Stress-1",pt.case,4(i-1)+mask+1,"",
                                    "pH sign=$sign_ph; activity sign=$sign_m",sys,p,pt.reference,x,f))
        end
    end
    return points
end

function trace_metals()
    db = load_database(:wateq4f)
    metals = ["Cu(2)","Zn","Cd","Pb","Fe(3)"]
    phases = ["Gypsum","Anhydrite","Calcite","Dolomite","Tenorite","Smithsonite","Otavite","Cerussite","Goethite"]
    major = Dict("Na"=>1.0,"Cl"=>1.0,"Ca"=>0.004,"Mg"=>0.008,"S(6)"=>0.01,"C(4)"=>0.002)
    sys = compile_system(db;elements=sort!(union(collect(keys(major)),metals)),phases,redox_mode=:fixed)
    points = ArenaPoint[]
    for tc in (25.,60.,90.), ph in (5.,7.,9.), exponent in range(-12.,-10.;length=6)
        input = copy(major)
        for (j,e) in enumerate(metals)
            input[e] = 10.0^exponent*(1+(j-1)/4)
        end
        initial = speciate(sys,input;tc,patm=10.,pH=ph,pe=8.)
        initial.converged || error("Trace-metal inventory preparation failed at $tc/$ph/$exponent")
        p = with_phases(initial,sys,Dict(name=>(0.,name=="Gypsum" ? 0.006 : 0.) for name in phases))
        push!(points,ArenaPoint("Stress-2","wateq4f_trace",length(points)+1,"",
                                "initial pH $ph",sys,p,Dict{String,Float64}(),nothing,exponent))
    end
    return points
end

function transition_band()
    db = load_database(:pitzer)
    phases = ["Gypsum","Anhydrite","Calcite","Dolomite","Halite","Thenardite","Mirabilite","Glauberite"]
    input = Dict("Na"=>0.4,"Cl"=>0.4,"Mg"=>0.006,"Ca"=>0.0003,"S(6)"=>0.0003,"C(4)"=>0.0001)
    sys = compile_system(db;elements=collect(keys(input)),phases,redox_mode=:nonredox)
    calcium_sulfates = [phase_index(sys,name) for name in phases[1:2]]
    points = ArenaPoint[]
    for tc in (20.,55.,90.)
        base = speciate(sys,input;tc,patm=15.,pH=7.)
        base.converged || error("Transition inventory preparation failed")
        enabled = Dict(name=>(0.,0.) for name in phases)
        p0 = with_phases(base,sys,enabled)
        mask = copy(p0.phase_active_mask)
        mask[calcium_sulfates] .= false
        control = Solvio._rebuild_problem(sys,p0;phase_active_mask=mask)
        function affinity(dose)
            r = equilibrate(sys,add_reaction(control,sys,"CaSO4:2H2O"=>dose))
            r.converged || error("Unable to locate calcium sulfate transition at $tc C")
            return maximum(r.phase_si[calcium_sulfates])
        end
        lo,hi = 0.0,0.12
        affinity(lo)<0<affinity(hi) || error("Transition lies outside the declared bracket")
        for _ in 1:35
            mid = (lo+hi)/2
            if affinity(mid)>0
                hi=mid
            else
                lo=mid
            end
        end
        critical = (lo+hi)/2
        deltas = 10.0 .^ collect(range(-8,-4;length=10))
        for delta in vcat(-reverse(deltas),0.,deltas)
            p = add_reaction(p0,sys,"CaSO4:2H2O"=>(critical+delta))
            push!(points,ArenaPoint("Stress-3","sulfate_$(Int(tc))C",length(points)+1,"",
                                    "CaSO4 onset $critical mol",sys,p,Dict{String,Float64}(),nothing,delta))
        end
    end
    return points
end

function derivative_sample(official,seed,trace,band)
    choice = vcat(official[[1,2,26,63,102,123,141,153,183]],
                  seed[[1,17,33,49]],trace[[1,12,23,34,45]],band[[1,11,22,32,43,53]])
    return [ArenaPoint("Stress-4",p.case,p.step,p.archive_mode,p.family*" "*p.description,p.system,p.problem,
                       p.reference,p.x0,p.level) for p in choice]
end
