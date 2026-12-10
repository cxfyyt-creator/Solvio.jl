using GeoChem, Test, ForwardDiff

@testset "PK2004 metadata, alias and rate units" begin
    db=load_kinetics_db()
    @test length(db.metadata.minerals)==22
    @test db.metadata.reference_temperature_K==298.15
    @test db.minerals["calcite"].molar_mass_g_mol≈100.0869
    @test tst_rate_law(db,"K_FELDSPAR").mechanisms[2].log_k25==-12.41
    @test tst_rate_law(db,"Chlorite(14A)").mechanisms[1].Ea_kJ_mol==88
    @test_throws ArgumentError tst_rate_law(db,"Aragonite")
    sys=compile_system(load_database(:phreeqc);elements=["Si"],phases=["Quartz"])
    state=KineticState(sys,zeros(nspecies(sys)),zeros(nspecies(sys)),[-20.],nothing,1,false)
    law=tst_rate_law(db,"QUARTZ")
    r(t)=kinetic_rate(law,1.,state,t,1.)
    @test r(25.)≈10.0^-13.40
    @test r(60.)/r(25.)≈exp(90900/8.31446261815324*(1/298.15-1/333.15))
    @test ForwardDiff.derivative(r,25.)≈r(25.)*90900/(8.31446261815324*298.15^2)
end

@testset "Surface areas, affinity and zero-stock boundary" begin
    @test surface_area(ConstantArea(2.),0.)==2
    mass=MassProportionalArea(2.,100.;seed_area=0.3)
    @test surface_area(mass,0.1)≈20.
    @test surface_area(mass,0.;precipitating=true)==0.3
    @test ForwardDiff.derivative(x->surface_area(mass,x),.1)≈200.
    core=ShrinkingCoreArea(4.,2.;seed_area=.2)
    @test surface_area(core,.25)≈1. atol=1e-8
    @test isfinite(ForwardDiff.derivative(x->surface_area(core,x),0.))
    @test surface_area(core,0.)==0.
    @test surface_area(core,0.;precipitating=true)==.2
    sys=compile_system(load_database(:phreeqc);elements=["Si"],phases=["Quartz"])
    law=TSTRateLaw((TSTMechanism(-4.,0.;q=.5),),mass)
    function rated(si)
        z=[zero(si) for _ in 1:nspecies(sys)]
        state=KineticState(sys,z,z,[si],nothing,1,false)
        kinetic_rate(law,0.1,state,25.,1.)
    end
    @test rated(0.)==0 && isfinite(ForwardDiff.derivative(rated,0.))
    @test rated(-.1)>0>rated(.1)
    lo=KineticState(sys,zeros(nspecies(sys)),zeros(nspecies(sys)),[-.1],nothing,1,false)
    hi=KineticState(sys,zeros(nspecies(sys)),zeros(nspecies(sys)),[.1],nothing,1,false)
    @test kinetic_rate(law,0.,lo,25.,1.)==0.
    @test kinetic_rate(law,0.,hi,25.,1.)<0.
end

function kinetic_test_cell(;law=CustomRateLaw((n,s,t,p,a)->a*n;params=.2),m=.001)
    sys=compile_system(load_database(:phreeqc);elements=["Si"],phases=["Quartz"])
    a=speciate(sys,Dict("Si"=>.0001))
    p=add_reaction(a,sys,Dict{String,Float64}())
    return KineticProblem(p,(KineticMineral("Quartz",m,law),))
end

@testset "Analytic PEA chain with an active fast phase" begin
    sys=compile_system(load_database(:phreeqc);elements=["Ca","S(6)","C(4)"],phases=["Calcite","Gypsum"])
    seed=speciate(sys,Dict("Ca"=>0.005,"S(6)"=>0.005,"C(4)"=>.002);pH=5.5)
    p=with_phases(seed,sys,Dict("Gypsum"=>(0.,.1)))
    law=CustomRateLaw((n,x,t,p,a)->n*(-expm1(log(10)*kinetic_si(x))))
    m=KineticMineral("Calcite",.01,law)
    k=KineticProblem(p,(m,))
    @test_throws ArgumentError KineticProblem(with_phases(seed,sys,Dict("Calcite"=>(0.,.1))),(m,))
    a=kinetic_rates_and_jacobian(k)
    b=kinetic_rates_and_jacobian(k;method=:finite_difference)
    @test a.equilibrium.phase_moles[phase_index(sys,"Gypsum")]>0
    @test a.equilibrium.phase_moles[phase_index(sys,"Calcite")]==0
    @test a.status===:smooth
    @test a.dr_dn≈b.dr_dn rtol=2e-5 atol=1e-7
    @test a.dr_db_eq≈b.dr_db_eq rtol=2e-5 atol=1e-7
    @test a.statistics.equilibrium_calls==1
    @test b.statistics.equilibrium_calls>a.statistics.equilibrium_calls
end

@testset "Reduced pe certificate and fast-phase boundary fallback" begin
    db=load_database(:phreeqc)
    sys=compile_system(db;elements=["Ca","S(6)","Si"],phases=["Gypsum","Quartz"],redox_mode=:free)
    water=speciate(sys,Dict("Si"=>1e-5);pe=4.)
    empty=add_reaction(water,sys,Dict{String,Float64}())
    seed=speciate(sys,Dict("Si"=>1e-5,"Ca"=>1e-3,"S(6)"=>1e-3);pe=4.)
    smooth=add_reaction(seed,sys,Dict{String,Float64}())
    m=KineticMineral("Quartz",.001,CustomRateLaw((n,x,t,p,a)->n*(1-exp10(kinetic_si(x)))))
    a=kinetic_rates_and_jacobian(KineticProblem(smooth,(m,));x0=seed.x)
    @test a.status===:reduced_smooth
    requires=KineticMineral("Quartz",.001,CustomRateLaw((n,x,t,p,a)->n;requires_pe=true))
    @test_throws GeoChem._KineticFailure kinetic_rates_and_jacobian(KineticProblem(smooth,(requires,));x0=seed.x)
    function si(amount)
        p=add_reaction(empty,sys,"CaSO4:2H2O"=>amount)
        r=equilibrate(sys,p)
        return r.phase_si[phase_index(sys,"Gypsum")]
    end
    l,h=.015,.0165
    for _ in 1:36
        mid=(l+h)/2
        if si(mid)>0
            h=mid
        else
            l=mid
        end
    end
    p=with_phases(water,sys,Dict("Gypsum"=>(0.,(l+h)/2)))
    b=kinetic_rates_and_jacobian(KineticProblem(p,(m,)))
    @test b.status===:fd_degenerate_boundary
    @test all(isfinite,b.dr_dn)
    @test b.statistics.fd_fallbacks==1
end

@testset "BE first order and BDF2 second order" begin
    k=kinetic_test_cell()
    errors(method)=[begin
        z=integrate_kinetics(k,(0.,2.);solver=KineticSolver(;method,dt0=h,rtol=1e-9,atol=1e-15,adaptive=false))
        abs(z.moles[1,end]-.001exp(-.4))
    end for h in (.25,.125,.0625)]
    be,bdf=errors(:be),errors(:bdf2)
    @test 1.85<be[2]/be[3]<2.1
    @test 3.7<bdf[2]/bdf[3]<4.3
    slow=kinetic_test_cell(;law=CustomRateLaw((n,x,t,p,a)->1e-12+zero(n)))
    z=integrate_kinetics(slow,(0.,1e8);solver=KineticSolver(;dt0=.1))
    @test first(z.step_sizes)==.1 && maximum(z.step_sizes)>=1e7
    @test z.moles[1,end]≈.0009 atol=2e-9
end

@testset "Exhaustion, conservation and independent threaded trajectories" begin
    law=CustomRateLaw((n,x,t,p,a)->1e-4+zero(n))
    k=kinetic_test_cell(;law,m=3.5e-4)
    s=KineticSolver(;method=:bdf2,dt0=.2,dt_max=2.,atol=1e-13,rtol=1e-6)
    f()=integrate_kinetics(k,(0.,10.);solver=s,saveat=(1.,3.,4.,5.))
    single=f()
    @test all(>=(0.),single.moles)
    @test single.moles[1,4]==0
    @test single.depletion_times[1]≈3.5 atol=1e-6
    @test single.max_balance_mol<1e-12
    out=Vector{KineticResult}(undef,8)
    Threads.@threads for i in eachindex(out)
        out[i]=f()
    end
    @test all(z->isequal(z.moles,single.moles) && isequal(z.step_sizes,single.step_sizes) &&
                isequal(z.depletion_times,single.depletion_times),out)
    println("KINETIC_THREADS ",Threads.nthreads()," bitwise=",length(out))
end
