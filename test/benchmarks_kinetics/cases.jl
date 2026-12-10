# Both engines use these model definitions. BASIC is emitted only as a native
# PHREEQC reference deck; the GeoChem implementation is ordinary Julia.
struct MineralSpec{L<:AbstractRateLaw}
    phase::String
    stock::Float64
    law::L
    reference_rate::String
    parameters::Tuple
end

function pwp(n,s,tc,patm,par)
    area,m0,beta=par
    tk=tc+273.15
    k1=exp10(.198-444/tk)
    k2=exp10(2.84-2177/tk)
    k3=tc<=25 ? exp10(-5.86-317/tk) : exp10(-1.1-1737/tk)
    size_factor=iszero(beta) ? one(n) : (n/m0)^beta
    terms=k1*exp10(kinetic_log_activity(s,"H+"))+k2*exp10(kinetic_log_activity(s,"CO2"))+
          k3*exp10(kinetic_log_activity(s,"H2O"))
    return 0.001area*m0*size_factor*terms*(-expm1(log(10)*(2/3)*kinetic_si(s)))
end

function pyrite_wrm(n,s,tc,patm,par)
    area,m0,beta,oxy,hydrogen=par
    (iszero(n) || kinetic_si(s)>=0) && return zero(n)
    return exp10(area-8.19)*m0*(n/m0)^beta*kinetic_molality(s,"O2")^oxy*
           kinetic_molality(s,"H+")^hydrogen
end

function calcite_official(stock,area,beta=0.)
    return MineralSpec("Calcite",stock,CustomRateLaw(pwp;params=(area,stock,beta)),
                       "Calcite",(area,beta))
end
function tst_mineral(db,phase,stock,area;seed=0.,precipitation_scale=1.)
    surface=seed>0 ? MassProportionalArea(0.,db.minerals[lowercase(phase)].molar_mass_g_mol;seed_area=seed) :
                     ConstantArea(area)
    law=tst_rate_law(db,phase;area=surface,precipitation_scale)
    return MineralSpec(phase,stock,law,"PK_"*replace(phase,'-'=>'_'),())
end

function kinetic_cases()
    pk=load_kinetics_db()
    return (
      (id="K1",tc=25.,patm=1.,pH=4.2,pe=4.,redox=false,oxygen=0.,
       initial=Dict("C(4)"=>.02),diagnostic=String[],fast=Dict{String,Tuple{Float64,Float64}}(),
       minerals=(calcite_official(.02,1000.,2/3),),
       times=vcat(0.,10.0.^range(0,5;length=16))),
      (id="K2",tc=60.,patm=100.,pH=4.,pe=4.,redox=false,oxygen=0.,
       initial=Dict("Na"=>.7,"Cl"=>.7,"C(4)"=>.08,"Ca"=>.003,"Al"=>2e-5,"Si"=>1e-4,"K"=>.004),
       diagnostic=["CO2(g)"],fast=Dict{String,Tuple{Float64,Float64}}(),
       minerals=(tst_mineral(pk,"Calcite",.08,.03),tst_mineral(pk,"Albite",.1,1.),
         tst_mineral(pk,"K-feldspar",.1,1.),tst_mineral(pk,"Quartz",.1,.5),
         tst_mineral(pk,"Kaolinite",0.,0.;seed=0.25)),
       times=vcat(0.,10.0.^range(-1,8;length=28))),
      (id="K3",tc=25.,patm=1.,pH=3.8,pe=4.,redox=false,oxygen=0.,
       initial=Dict("C(4)"=>.018,"Ca"=>.03,"S(6)"=>.03),diagnostic=String[],
       fast=Dict{String,Tuple{Float64,Float64}}(),
       minerals=(calcite_official(1e-5,50000.),tst_mineral(pk,"Gypsum",0.,0.;seed=.01)),
       times=vcat(0.,10.0.^range(0,6;length=25))),
      (id="K4",tc=25.,patm=1.,pH=7.5,pe=13.13971877025,redox=true,oxygen=.0003,
       initial=Dict("Na"=>.001,"Cl"=>.001,"C(4)"=>.002,"Ca"=>.001,"S(6)"=>.0002,
                    "Fe(2)"=>1e-7,"Fe(3)"=>1e-7),diagnostic=String[],
       fast=Dict("Goethite"=>(0.,0.)),
       minerals=(MineralSpec("Pyrite",.0005,CustomRateLaw(pyrite_wrm;params=(3.,.0005,.67,.5,-.11),
                                requires_pe=true),"Pyrite",(3.,.67,.5,-.11)),),
       times=vcat(0.,10.0.^range(0,log10(2e5);length=20)))
    )
end

function kinetic_problem(c)
    db=load_database(:phreeqc)
    phases=vcat([m.phase for m in c.minerals],collect(keys(c.fast)),c.diagnostic)
    if c.redox
        fixed=compile_system(db;elements=sort!(collect(keys(c.initial))),redox_mode=:fixed)
        aq=speciate(fixed,c.initial;tc=c.tc,patm=c.patm,pH=c.pH,pe=c.pe)
        sys=compile_system(db;elements=["Na","Cl","C(4)","Ca","S","Fe"],phases,redox_mode=:free)
        b=zeros(nelements(sys))
        for (label,n) in zip(fixed.elements,aq.problem.b_elements)
            b[GeoChem._pool_index(sys,label)]+=n
        end
        o2=species_index(fixed,"O2")
        delta=c.oxygen-(o2===nothing ? 0. : aq.moles[o2])
        stock=ExtensiveProblem(sys;tc=c.tc,patm=c.patm,b_elements=b,
                  B_O=aq.problem.B_O+2delta,B_H2O=aq.problem.B_H2O-4delta,Q_target=aq.problem.Q_target,
                  pH_prescribed=c.pH,pe_prescribed=c.pe,redox_supported=true,phase_active_mask=falses(nphases(sys)))
    else
        sys=compile_system(db;elements=sort!(collect(keys(c.initial))),phases,redox_mode=:nonredox)
        aq=speciate(sys,c.initial;tc=c.tc,patm=c.patm,pH=c.pH,pe=c.pe)
        stock=add_reaction(aq,sys,Dict{String,Float64}())
    end
    base=isempty(c.fast) ? stock : with_phases(stock,sys,c.fast)
    return KineticProblem(base,Tuple(KineticMineral(m.phase,m.stock,m.law) for m in c.minerals))
end

function emit_native_tst(io,m)
    law=m.law
    law isa TSTRateLaw || return
    println(io,m.reference_rate,"\n -start\n 10 si0 = SI(\"",m.phase,"\")")
    println(io," 20 if M <= 0 and si0 <= 0 then goto 200")
    if law.area isa ConstantArea
        println(io," 30 area0 = ",law.area.area)
    else
        println(io," 30 if si0 > 0 then area0 = ",law.area.seed_area)
    end
    println(io," 40 rate0 = 0")
    for (i,s) in enumerate(law.mechanisms)
        factors=join((endswith(name,"(g)") ? "*SR(\"$name\")^($expo)" : "*ACT(\"$name\")^($expo)"
                      for (name,expo) in s.catalysts))
        println(io,50+i," rate0 = rate0 + 10^(",s.log_k25,")*EXP(",
                -1000s.Ea_kJ_mol/8.31446261815324,"*(1/TK-1/298.15))",factors,
                "*(1-10^(",s.p,"*si0))")
        s.q==1 || error("Benchmark requires linear affinity in the native reference")
    end
    println(io," 100 moles = area0*rate0*TIME")
    println(io," 110 if si0 > 0 then moles = moles*",law.precipitation_scale)
    println(io," 200 SAVE moles\n -end")
end

function reference_deck(c,k)
    sys=k.base.system
    io=IOBuffer()
    println(io,"PRINT\n -reset false\n -status false\nSELECTED_OUTPUT 1\n -file kinetics.sel\n -reset false")
    println(io," -high_precision true\n -time true\n -state true\n -water true")
    headers=["clock_s","pH","pe","Ca","Fe","sulfate","I","O","H"]
    expressions=["TOTAL_TIME","-LA(\"H+\")","-LA(\"e-\")","TOT(\"Ca\")","TOT(\"Fe\")","TOT(\"S(6)\")","MU",
                 "TOTMOLE(\"O\")","TOTMOLE(\"H\")"]
    for (i,m) in enumerate(c.minerals)
        append!(headers,["n$i","si$i"])
        append!(expressions,["KIN(\"$(m.reference_rate)\")","SI(\"$(m.phase)\")"])
    end
    if haskey(c.fast,"Goethite")
        push!(headers,"goethite");push!(expressions,"EQUI(\"Goethite\")")
    end
    println(io,"USER_PUNCH 1\n -headings ",join(headers," "),"\n -start")
    for (i,x) in enumerate(expressions)
        println(io,10i," PUNCH ",x)
    end
    println(io," -end\nSOLUTION 1\n units mol/kgw\n -water 1\n temp ",c.tc,"\n pressure ",c.patm,
            "\n pH ",c.pH,"\n pe ",c.pe)
    for (label,v) in sort!(collect(c.initial);by=first)
        println(io," ",label," ",v)
    end
    c.oxygen>0 && println(io," O(0) ",2c.oxygen)
    if !isempty(c.fast)
        println(io,"EQUILIBRIUM_PHASES 1")
        for (name,(si,n)) in c.fast
            println(io," ",name," ",si," ",n)
        end
    end
    if any(m->m.law isa TSTRateLaw,c.minerals)
        println(io,"RATES")
        for m in c.minerals
            emit_native_tst(io,m)
        end
    end
    println(io,"KINETICS 1\n -cvode true\n -cvode_steps 2000\n -cvode_order 5\n -bad_step_max 1000")
    for m in c.minerals
        println(io," ",m.reference_rate,"\n  -formula ",sys.database.phases[m.phase].formula," 1",
                "\n  -m0 ",m.stock,"\n  -m ",m.stock,"\n  -tol 1e-12")
        isempty(m.parameters) || println(io,"  -parms ",join(m.parameters," "))
    end
    steps=c.redox ? vcat(0.,diff(c.times)) : diff(c.times)
    println(io," -steps ",join(steps," ")," seconds")
    println(io,"INCREMENTAL_REACTIONS true\nEND")
    return String(take!(io))
end
