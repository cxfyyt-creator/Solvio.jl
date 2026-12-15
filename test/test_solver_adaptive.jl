using Solvio, Test
using LinearAlgebra: dot

@testset "Adaptive solver API is available" begin
    @test isdefined(Solvio,:AdaptiveEquilibriumSolver)
    @test isdefined(Solvio,:AdaptiveDiagnostics)
end

@testset "Adaptive recovery distinguishes invalid seeds from early stops" begin
    sys = compile_system(load_database(:phreeqc); elements=["Ca", "C(4)"],
                         phases=["Calcite"], redox_mode=:nonredox)
    water = speciate(sys, Dict("Ca" => 0.002, "C(4)" => 0.002); pH=6.0)
    problem = with_phases(water, sys, Dict("Calcite" => (0.0, 0.01)))
    solver = AdaptiveEquilibriumSolver()
    cold = equilibrate(sys, problem; solver)
    @test cold.converged
    # Both seeds are finite. Only the high water activity reaches the progress monitor.
    for (index, value, stops) in ((cold.layout.mh2o, -11.0, 0), (cold.layout.ah2o, 0.03, 1))
        seed = copy(cold.x)
        seed[index] = value
        diagnostics = AdaptiveDiagnostics()
        result = equilibrate(sys, problem; solver, x0=seed, diagnostics)
        @test result.converged
        @test diagnostics.path === :sanitized_cold
        @test diagnostics.attempts == 2
        @test diagnostics.early_stops == stops
        @test isequal(result.x, cold.x)
    end
end

@testset "Extreme evaporation preserves inventories during gypsum precipitation" begin
    db = load_database(:phreeqc)
    totals = Dict("Ca" => 0.0035, "S(6)" => 0.007, "Cl" => 1e-9)
    sys = compile_system(db; elements=sort!(collect(keys(totals))), phases=["Gypsum"], redox_mode=:free)
    solver = AdaptiveEquilibriumSolver()
    for mass in (1.0, 0.003)
        # Scaling the entire batch preserves the reference molalities and saturation indices.
        initial = speciate(sys, totals; pH=7.0, pe=4.0, mass_water=mass, solver)
        batch = with_phases(initial, sys, Dict("Gypsum" => (0.0, 0.0)))
        removal = -55.3 * mass
        problem = add_reaction(batch, sys, "H2O" => removal)
        previous = equilibrate(sys, add_reaction(batch, sys, "H2O" => removal * 19 / 20); solver)
        @test previous.converged
        for x0 in (nothing, previous.x)
            result = equilibrate(sys, problem; solver, x0)
            @test result.converged
            @test result.pe_status === :unresolved && result.pe_final === nothing
            @test 0.0 < result.mass_water < 0.005
            @test result.mass_water ≈ 0.003589596804735 * mass rtol=1e-5
            @test only(result.phase_moles) ≈ 0.003485938309348 * mass rtol=1e-5
            @test abs(only(result.phase_si)) < 1e-9
            @test result.ionic_strength ≈ 1.953464890384 rtol=1e-5
            @test result.pH ≈ 6.107611785079 atol=1e-4
            @test maximum(abs, vcat(sys.elem_matrix * result.moles + sys.phase_elem * result.phase_moles - problem.b_elements,
                                    dot(sys.species_o, result.moles) + dot(sys.phase_o, result.phase_moles) - problem.B_O,
                                    dot(sys.species_q, result.moles) + dot(sys.phase_q, result.phase_moles) - problem.B_H2O,
                                    dot(sys.species_charge, result.moles) - problem.Q_target)) < 1e-12
        end
    end
end

function adaptive_inventory_ok(z)
    sys,p,l=z.system,z.problem,z.layout
    ws=EquilibriumWorkspace(sys)
    residual=residual!(similar(z.x),z.x,p,sys,l,ws)
    elements=[i for i in 1:nelements(sys) if i!=l.charge_element_idx]
    difference=sys.elem_matrix*z.moles+sys.phase_elem*z.phase_moles-p.b_elements
    return z.converged && physical_convergence_check(z.x,p,sys,l,ws) &&
           Solvio._inventory_polished(residual,p,l) &&
           maximum(abs,difference[elements];init=0.)<1e-12 &&
           all(!p.phase_active_mask[i] || z.phase_si[i]-p.si_targets[i]>=-1e-8 ||
               iszero(z.phase_moles[i]) for i in 1:nphases(sys))
end

@testset "Adaptive solver preserves the locked ten final states" begin
    db=load_database(:phreeqc)
    manifest=JSON3.read(read(joinpath(_BENCHMARK_DIR,"cases.json"),String))
    d=AdaptiveDiagnostics()
    for c in manifest.cases
        fb,_=_benchmark_case(db,c,zeros(BigFloat,4))
        z=equilibrate(fb.system,fb.problem;solver=AdaptiveEquilibriumSolver(),diagnostics=d)
        @test adaptive_inventory_ok(z)
        @test abs(z.pH-fb.pH)<1e-7
        @test z.pe_status===fb.pe_status
        @test d.path!==:failed
    end
end

function adaptive_hot_metals()
    db=load_database(:wateq4f)
    m=Dict("Fe(2)"=>.005,"Fe(3)"=>.002,"Al"=>.005,"Mn(2)"=>.001,"Cu(2)"=>.001,
           "Zn"=>.002,"U(6)"=>5e-5,"Ca"=>.005,"S(6)"=>.03150314119907,"Cl"=>.002,"C(4)"=>.001)
    labels=sort!(collect(keys(m)))
    initial=compile_system(db;elements=labels,redox_mode=:fixed)
    r=speciate(initial,m;tc=60.,pH=2.2,pe=11.)
    phases=["Goethite","Gibbsite","Gypsum","Tenorite","Smithsonite","Manganite","Pyrochroite"]
    sys=compile_system(db;elements=sort!(vcat(collect(initial.elements),["Na"])),phases,redox_mode=:free)
    b=zeros(nelements(sys))
    for (e,n) in zip(initial.elements,r.problem.b_elements)
        b[Solvio._pool_index(sys,e)]+=n
    end
    early=ExtensiveProblem(sys;tc=60.,b_elements=b,B_O=r.problem.B_O,B_H2O=r.problem.B_H2O,
            Q_target=r.problem.Q_target,pH_prescribed=2.2,pe_prescribed=11.,redox_supported=true,
            phase_active_mask=falses(nphases(sys)))
    return sys,with_phases(early,sys,Dict(n=>(0.,0.) for n in phases))
end

@testset "Adaptive thermal continuation and nonphysical-guess recovery" begin
    d=AdaptiveDiagnostics()
    s=AdaptiveEquilibriumSolver()
    sys,p=adaptive_hot_metals()
    for (dose,ph,pe) in ((.04622690140677826,5.186307240538,-1.513276613126),
                          (.04806048882981807,6.234445941234,-2.705037599698),
                          (.04914965982484349,7.126862883781,-3.721723312598),
                          (.04970437493378332,8.051374526013,-4.776487694486),
                          (.050469978739550295,8.807692202588,-5.654670745968))
        q=add_reaction(p,sys,"NaOH"=>dose)
        z=equilibrate(sys,q;solver=s,diagnostics=d)
        @test adaptive_inventory_ok(z)
        @test z.pH≈ph atol=2e-6
        @test z.pe_final≈pe atol=2e-6
        @test d.path===:homotopy_temp && d.continuation_steps>0 && d.total_iterations>=z.iterations
    end
    sys,p=freeze_high_pitzer_case()
    z=equilibrate(sys,p;solver=s,diagnostics=d)
    @test adaptive_inventory_ok(z)
    @test z.water_activity≈.9060575888452 atol=1e-5
    @test z.ionic_strength≈4.000989482393 atol=.002
    @test d.path===:primary_thermal && d.legacy_thermal_restarts>0
    poison=copy(z.x)
    poison[z.layout.ah2o]=2.99
    poison[first(z.layout.mb)]=Inf
    q=equilibrate(sys,p;x0=poison,solver=s,diagnostics=d)
    @test adaptive_inventory_ok(q)
    @test d.path===:sanitized_cold
    @test isequal(q.x,z.x)

    sys,r=phase4a_mineral_case(:calcite)
    new=equilibrate(sys,r.problem;x0=r.x,solver=s,diagnostics=d)
    sen=implicit_sensitivity(sys,new)
    @test d.path===:primary_fast
    @test sen.certificate.smooth
    ref=phase4a_high_precision_difference(sys,new,sen.param_map)
    @test maximum(abs,phase4a_sensitivity_matrix(sen)-ref)<1e-6
end

@testset "Adaptive batch and caller-owned diagnostics are deterministic" begin
    sys,problems=phase4a_batch_problems(200)
    a=[AdaptiveDiagnostics() for _ in problems]
    b=[AdaptiveDiagnostics() for _ in problems]
    solver=AdaptiveEquilibriumSolver()
    serial=batch_solve(sys,problems;solver,threaded=false,ntasks=4,diagnostics=a)
    parallel=batch_solve(sys,problems;solver,threaded=true,ntasks=4,diagnostics=b)
    @test all(adaptive_inventory_ok,serial)
    @test all(phase4a_same_state(x,y) for (x,y) in zip(serial,parallel))
    @test all((x.path,x.total_iterations,x.polished)==(y.path,y.total_iterations,y.polished) for (x,y) in zip(a,b))
    @test_throws ArgumentError batch_solve(sys,problems[1:2];solver,threaded=true,diagnostics=fill(a[1],2))
    println("ADAPTIVE_BATCH ",Threads.nthreads()," threads ",count(r->r.converged,serial),"/",length(serial))
end
