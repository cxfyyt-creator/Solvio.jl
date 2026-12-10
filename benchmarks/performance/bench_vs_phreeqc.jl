include(joinpath(@__DIR__,"..","solver_arena","run_arena_4b1.jl"))

const TRIALS=5
const PHREEQC_INSTALL=get(ENV,"GEOCHEM_PHREEQC_DIR",raw"C:\Program Files\USGS\phreeqc-3.8.6-17100-x64")
const PHREEQC_EXE=joinpath(PHREEQC_INSTALL,"bin","ClrRelease","phreeqc.exe")

function prepare_workloads()
    db=load_database(:phreeqc)
    carbonate=compile_system(db;elements=["C(4)","Ca"],phases=["Calcite","CO2(g)"],redox_mode=:nonredox)
    A=NamedTuple[]
    for t in range(25.,150.;length=20), p in range(t<=100 ? 1. : 6.,300.;length=50)
        m=Dict{String,Float64}()
        phases=Dict("Calcite"=>(0.,10.),"CO2(g)"=>(log10(p),10.))
        push!(A,(;tc=t,patm=p,m,phases,reactants=Dict{String,Float64}(),dose=0.))
    end
    pdb=load_database(:pitzer)
    salts=compile_system(pdb;elements=["Na","Cl","Ca","S(6)"],phases=["Gypsum","Anhydrite","Halite"],
                         redox_mode=:nonredox)
    B=NamedTuple[]
    for salinity in range(2.2,4.2;length=20), evap in range(0.,32.;length=25)
        phases=Dict("Gypsum"=>(0.,0.15),"Anhydrite"=>(0.,0.),"Halite"=>(0.,0.))
        push!(B,(;tc=25.,patm=1.,m=Dict("Na"=>salinity,"Cl"=>salinity,"Ca"=>.005,"S(6)"=>.005),
                 phases,reactants=Dict("H2O"=>-1.),dose=evap))
    end
    redox=compile_system(db;elements=["C","Ca","Cl","Fe","Na","S"],redox_mode=:free,
                         phases=["Pyrite","Goethite","Calcite","CO2(g)","Gypsum"])
    C=NamedTuple[]
    phases=Dict("Pyrite"=>(0.,10.),"Goethite"=>(0.,10.),"Calcite"=>(0.,10.),
                "CO2(g)"=>(-3.5,10.),"Gypsum"=>(0.,0.))
    for dose in range(0.,.05;length=500)
        push!(C,(;tc=25.,patm=1.,m=Dict{String,Float64}(),phases,reactants=Dict("O2"=>1.,"NaCl"=>.5),dose))
    end
    return (("A",:phreeqc,carbonate,A),("B",:pitzer,salts,B),("C",:phreeqc,redox,C))
end

function problem_at(sys,init_sys,c)
    # A prescribed pH solution is prepared as an external stock in both engines.
    source=speciate(init_sys,c.m;tc=c.tc,patm=c.patm,pH=7.,pe=4.)
    source.converged || error("Initial stock failed in workload")
    b=init_sys===sys ? source.problem.b_elements : zeros(nelements(sys))
    base=ExtensiveProblem(sys;tc=c.tc,patm=c.patm,b_elements=b,B_O=source.problem.B_O,
                           B_H2O=source.problem.B_H2O,Q_target=source.problem.Q_target,
                           pe_prescribed=4.,pH_prescribed=7.,redox_supported=sys.redox_mode===:free,
                           phase_active_mask=falses(nphases(sys)))
    p=with_phases(base,sys,c.phases)
    atoms=Dict{String,Float64}()
    for (formula,factor) in c.reactants,(e,n) in parse_formula_strict(formula)
        atoms[e]=get(atoms,e,0.)+n*factor*c.dose
    end
    return isempty(atoms) ? p : add_reaction(p,sys,atoms)
end

function write_deck(path,configs,sys)
    open(path,"w") do io
        println(io,"PRINT\n -reset false\n -status false\nSELECTED_OUTPUT 1\n -file matched.sel\n -reset false")
        println(io," -high_precision true\n -simulation true\n -state true\n -water true")
        println(io,"USER_PUNCH 1\n -headings pH pe I aw ",join(("si"*string(i) for i in 1:nphases(sys))," "),
                " ",join(("n"*string(i) for i in 1:nphases(sys))," "))
        expressions=vcat(["-LA(\"H+\")","-LA(\"e-\")","MU","ACT(\"H2O\")"],
                         ["SI(\"$n\")" for n in sys.phase_names],["EQUI(\"$n\")" for n in sys.phase_names])
        println(io," -start")
        for (i,expr) in enumerate(expressions)
            println(io,10i," PUNCH ",expr)
        end
        println(io," -end")
        for (i,c) in enumerate(configs)
            println(io,"SOLUTION ",i,"\n units mol/kgw\n -water 1\n pH 7\n pe 4\n temp ",c.tc,"\n pressure ",c.patm)
            for (k,v) in sort!(collect(c.m);by=first)
                println(io," ",k," ",v)
            end
            println(io,"EQUILIBRIUM_PHASES ",i)
            for (n,(si,amount)) in sort!(collect(c.phases);by=first)
                println(io," ",n," ",si," ",amount)
            end
            if !isempty(c.reactants)
                println(io,"REACTION ",i)
                for (n,a) in sort!(collect(c.reactants);by=first)
                    println(io," ",n," ",a)
                end
                println(io," ",c.dose," moles")
            end
            println(io,"REACTION_PRESSURE ",i,"\n ",c.patm,"\nEND")
        end
    end
end

function parse_phreeqc(file,n)
    lines=filter(!isempty,strip.(readlines(file)))
    names=strip.(split(first(lines),'\t'))
    rows=[Dict(zip(names,strip.(split(l,'\t')))) for l in lines[2:end]]
    active=filter(r->r["state"]=="react",rows)
    length(active)==n || error("PHREEQC produced $(length(active))/$n reaction rows")
    for (i,r) in enumerate(active)
        parse(Int,r["sim"])==i || error("Simulation mismatch at $i")
    end
    return active
end

function run_native(folder,input,dat)
    exe=Cmd(Cmd([PHREEQC_EXE,input,"native.pqo",dat]);dir=folder,windows_hide=true)
    t=time_ns()
    proc=open(joinpath(folder,"console.txt"),"w") do io
        run(pipeline(ignorestatus(exe),stdout=io,stderr=io))
    end
    elapsed=(time_ns()-t)/1e9
    success(proc) || error("PHREEQC failed: "*read(joinpath(folder,"console.txt"),String))
    return elapsed
end

function timed_geo(threaded)
    output=Dict()
    for (name,_,sys,configs) in prepare_workloads()
        init_sys=sys.redox_mode===:free ? compile_system(sys.database;elements=String[],redox_mode=:nonredox) : sys
        problem_at(sys,init_sys,first(configs))
        build=@elapsed problems=[problem_at(sys,init_sys,c) for c in configs]
        solve()=batch_solve(sys,problems;solver=AdaptiveEquilibriumSolver(),threaded)
        combined()=begin
            r=solve()
            s=batch_sensitivity(sys,r;threaded,include_Q_target=true,include_si_targets=true)
            (;r,s)
        end
        solve()
        combined()
        solves=[@elapsed solve() for _ in 1:TRIALS]
        both=[@elapsed combined() for _ in 1:TRIALS]
        z=combined()
        vals=[(;converged=r.converged,pH=safe_number(r.pH),pe=r.pe_final,W=safe_number(r.mass_water),
                I=safe_number(r.ionic_strength),aw=safe_number(r.water_activity),si=safe_number.(r.phase_si),
                n=safe_number.(r.phase_moles)) for r in z.r]
        output[name]=(;build,solves,both,vals,smooth=count(s->s.certificate.smooth,z.s))
        println("GeoChem threads=",Threads.nthreads()," ",name," converged=",count(r->r.converged,z.r),"/",length(z.r))
        flush(stdout)
    end
    return output
end
safe_number(x) = isfinite(x) ? x : nothing

function timing_row(workload,method,n,t,startup,setup,smooth)
    s=median(t)
    return (;kind="timing",workload,method,points=n,seconds=s,us_per_cell=1e6s/n,
             cells_s=n/s,speedup=startup/s,setup_s=setup,smooth,replicates_s=join(t,";"))
end

function validation(workload,native,g1,g4,sys,configs)
    rows=NamedTuple[]
    @assert length(native)==length(g1)==length(g4)==length(configs)
    number(r,k)=parse(Float64,r[k])
    for (i,(ph,a,b)) in enumerate(zip(native,g1,g4))
        same = isequal(a,b)
        pH= a.pH===nothing ? missing : abs(a.pH-number(ph,"pH"))
        pe= sys.redox_mode===:free && a.pe!==nothing ? abs(a.pe-number(ph,"pe")) : missing
        water= a.W===nothing ? missing : abs(a.W-number(ph,"mass_H2O"))
        strength= a.I===nothing ? missing : abs(a.I-number(ph,"I"))
        aw= a.aw===nothing ? missing : abs(a.aw-number(ph,"aw"))
        si=[abs(a.si[j]-number(ph,"si"*string(j))) for j in 1:nphases(sys)
            if a.si[j]!==nothing && number(ph,"si"*string(j))>-99.98]
        phase=[abs(a.n[j]-number(ph,"n"*string(j))) for j in 1:nphases(sys) if a.n[j]!==nothing]
        errors=collect(skipmissing([pH,pe,water,strength,aw,maximum(si;init=0.),maximum(phase;init=0.)]))
        # Keep the precise errors even when the physical or numerical comparison fails.
        matched=a.converged && b.converged && same && (sys.redox_mode!==:free || !ismissing(pe)) &&
                !isempty(errors) && maximum(errors)<1e-4
        push!(rows,(;kind="validation",workload,step=i,tc=configs[i].tc,patm=configs[i].patm,
                     converged=a.converged,bitwise=same,matched,delta_pH=pH,delta_pe=pe,delta_W=water,
                     delta_I=strength,delta_aw=aw,delta_SI=maximum(si;init=0.),delta_phase=maximum(phase;init=0.)))
    end
    return rows
end

function report_vs(path,timing,checks)
    open(path,"w") do io
        println(io,"# GeoChem / PHREEQC 3.8.6-17100 绝对耗时\n")
        println(io,"A 方解石–CO₂ 温压网格 1000 点，B Pitzer 混盐去水 500 点，C 黄铁矿氧化 500 点。各点独立冷启动。A 在高于 100 °C 时从 6 atm 起扫，以维持液相。\n")
        println(io,"| 工作负载 | 执行方式 | 中位 s | μs / 点 | 点 / s | 相对 PHREEQC |")
        println(io,"|---|---|---:|---:|---:|---:|")
        for r in timing
            mdrow(io,r.workload,r.method,r.seconds,r.us_per_cell,r.cells_s,r.speedup)
        end
        println(io,"\n每个 PHREEQC 工作负载为一次可执行程序调用，空输入基线单列且未减除。PHREEQC 批次内部包含初始液配分，GeoChem 的相同库存准备单列于 CSV，求解与全参数隐式微分各自 JIT 预热后测 5 次，BLAS 均为单线程。\n")
        println(io,"| 负载 | 误差 <1e-4 | 串并行逐位一致 | 最大 ΔpH | 最大 Δpe | 最大 ΔI | 最大 ΔSI | 最大相量差 mol |")
        println(io,"|---|---:|---:|---:|---:|---:|---:|---:|")
        for name in ("A","B","C")
            a=filter(r->r.workload==name,checks)
            mdrow(io,name,"$(count(r->r.matched,a))/$(length(a))","$(count(r->r.bitwise,a))/$(length(a))",
                  maxvalue(a,:delta_pH),maxvalue(a,:delta_pe),maxvalue(a,:delta_I),maxvalue(a,:delta_SI),maxvalue(a,:delta_phase))
        end
        println(io,"\n任一主要观测量超过绝对阈值的工况均保留；存在未通过工况时，耗时比描述运行负载，不能当作同精度加速比。完整逐点差值包括水质量和水活度。")
        println(io,"\nJulia ",VERSION,"；PHREEQC executable SHA-256 `",digest(PHREEQC_EXE),"`。")
        for db in ("phreeqc","pitzer")
            p=joinpath(PHREEQC_INSTALL,"database",db*".dat")
            println(io,"- `",db,".dat` SHA-256 `",digest(p),"`")
        end
    end
end

function main_vs()
    BLAS.set_num_threads(1)
    if length(ARGS)==2 && ARGS[1]=="--worker"
        Threads.nthreads()==1 || error("Serial worker must have one Julia thread")
        open(io->JSON3.write(io,timed_geo(false)),ARGS[2],"w")
        return
    end
    Threads.nthreads()==4 || error("Run the coordinator with -t 4")
    isfile(PHREEQC_EXE) || error("PHREEQC 3.8.6 executable missing at $PHREEQC_EXE")
    for key in ("TEMP","TMP")
        occursin(r"[\s#]",ENV[key]) && error("Unsafe temporary path")
    end
    mktempdir(;prefix="geochem_vs_phreeqc_") do d
        serial=joinpath(d,"serial.json")
        run(`$(Base.julia_cmd()) --startup-file=no --threads=1 --project=$ROOT $(@__FILE__) --worker $serial`)
        g1=JSON3.read(read(serial))
        g4=JSON3.read(JSON3.write(timed_geo(true)))
        timing, checks=NamedTuple[],NamedTuple[]
        for (name,database,sys,configs) in prepare_workloads()
            dir=mkdir(joinpath(d,name))
            dat=joinpath(PHREEQC_INSTALL,"database",String(database)*".dat")
            write_deck(joinpath(dir,"work.pqi"),configs,sys)
            write(joinpath(dir,"empty.pqi"),"PRINT\n -reset false\nEND\n")
            run_native(dir,"work.pqi",dat)
            occursin("PHREEQC-3.8.6",read(joinpath(dir,"console.txt"),String)) ||
                error("Unexpected PHREEQC version banner")
            t=[run_native(dir,"work.pqi",dat) for _ in 1:TRIALS]
            native=parse_phreeqc(joinpath(dir,"matched.sel"),length(configs))
            startup=[run_native(dir,"empty.pqi",dat) for _ in 1:TRIALS]
            push!(timing,timing_row(name,"PHREEQC",length(configs),t,median(t),missing,missing),
                  timing_row(name,"PHREEQC empty startup",1,startup,median(startup),missing,missing))
            for (threads,g) in ((1,g1[name]),(4,g4[name]))
                for (label,values) in (("solve",g.solves),("solve + full implicit",g.both))
                    push!(timing,timing_row(name,"GeoChem t$threads "*label,length(configs),values,
                                          median(t),g.build,g.smooth))
                end
            end
            append!(checks,validation(name,native,g1[name].vals,g4[name].vals,sys,configs))
            println("PHREEQC ",name," ",length(native),"/",length(configs))
        end
        output=mkpath(joinpath(BENCHMARK_OUTPUT,"performance"))
        write_csv(joinpath(output,"results_vs_phreeqc.csv"),vcat(timing,checks))
        report_vs(joinpath(output,"REPORT_VS_PHREEQC.md"),timing,checks)
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    main_vs()
end
