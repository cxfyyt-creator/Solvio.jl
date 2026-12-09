using GeoChem, Test, ForwardDiff, JSON3

@testset "Phase 4B-1 backend contract" begin
    have_min = try
        LMANCPSolver(ncp=:min)
        true
    catch err
        err isa MethodError || rethrow()
        false
    end
    @test have_min
    @test isdefined(GeoChem, :XLMASolver)
    if have_min && isdefined(GeoChem, :XLMASolver)
        sys = compile_system(load_database(:phreeqc); elements=["Ca","S(6)"], phases=["Gypsum"])
        water = speciate(sys, Dict("Ca"=>0.001, "S(6)"=>0.001))
        p = with_phases(water, sys, Dict("Gypsum"=>(0.,0.02)))
        reference = equilibrate(sys, p)
        for solver in (LMANCPSolver(ncp=:min), XLMASolver())
            r = equilibrate(sys, p; solver)
            @test r.converged
            @test physical_convergence_check(r.x,r.problem,sys,r.layout,EquilibriumWorkspace(sys))
            @test r.phase_moles ≈ reference.phase_moles atol=1e-10 rtol=0
            @test abs(r.pH-reference.pH) < 1e-7
        end
        @test_throws ArgumentError LMANCPSolver(ncp=:bad)
    end
end


@testset "Min complementarity sign, generalized derivative and allocations" begin
    phi(a,b) = GeoChem._min_residual(a,b)
    @test phi(0.4,0.1) == -0.1
    @test phi(-0.4,0.1) == 0.4
    @test ForwardDiff.derivative(a -> phi(a,0.2),0.2) == -1
    @test ForwardDiff.derivative(b -> phi(0.2,b),0.1) == -1
    sys = compile_system(load_database(:phreeqc); elements=["Ca","S(6)"],phases=["Gypsum"])
    water = speciate(sys,Dict("Ca"=>0.001,"S(6)"=>0.001))
    p = with_phases(water,sys,Dict("Gypsum"=>(0.,0.02)))
    r = equilibrate(sys,p;solver=LMANCPSolver(:min))
    dual = ForwardDiff.Dual.(r.x,0.2)
    for x in (r.x,dual)
        bytes = solver_residual_allocation(similar(x),x,r.problem,sys,r.layout,EquilibriumWorkspace(sys,eltype(x)))
        @test bytes == 0
        println("MIN_NCP_RESIDUAL_BYTES ",eltype(x)," ",bytes)
    end
end

function phase4b_compare_equilibria(sys, prob, reference)
    for solver in (LMANCPSolver(:min),XLMASolver())
        r = equilibrate(sys,prob;solver)
        @test r.converged
        @test physical_convergence_check(r.x,r.problem,sys,r.layout,EquilibriumWorkspace(sys))
        @test GeoChem._inventory_polished(residual!(similar(r.x),r.x,r.problem,sys,r.layout,EquilibriumWorkspace(sys)),
                                          r.problem,r.layout)
        @test maximum(abs,sys.elem_matrix*r.moles+sys.phase_elem*r.phase_moles-prob.b_elements) < 1e-12
        @test abs(r.pH-reference.pH) < 1e-7
        @test maximum(abs,r.phase_moles-reference.phase_moles;init=0.) < 1e-7
        @test r.pe_status === reference.pe_status
        if reference.pe_status === :identified
            @test abs(r.pe_final-reference.pe_final) < 1e-7
        end
    end
end

@testset "Phase 4B-1 backend physical parity" begin
    for label in (:gypsum,:calcite)
        sys,r = phase4a_mineral_case(label)
        phase4b_compare_equilibria(sys,r.problem,r)
    end
    sys,p = ext_pyrite_problem(0.05)
    phase4b_compare_equilibria(sys,p,equilibrate(sys,p))
    sys = compile_system(load_database(:pitzer); elements=["Na","Cl","Ca","S(6)"],
                         phases=["Gypsum","Anhydrite"])
    water = speciate(sys,Dict("Na"=>1.5,"Cl"=>1.5,"Ca"=>.008,"S(6)"=>.008);tc=35.,patm=20.)
    p = with_phases(water,sys,Dict("Gypsum"=>(0.,0.08),"Anhydrite"=>(0.,0.)))
    phase4b_compare_equilibria(sys,p,equilibrate(sys,p))
    db = load_database(:phreeqc)
    manifest = JSON3.read(read(joinpath(_BENCHMARK_DIR,"cases.json"),String))
    for case in manifest.cases
        @testset "$(case.id)" begin
            r,_ = _benchmark_case(db,case,zeros(BigFloat,4))
            phase4b_compare_equilibria(r.system,r.problem,r)
        end
    end
end

@testset "Phase 4B-1 implicit derivatives across backends" begin
    sys,reference = phase4a_mineral_case(:calcite)
    ref = implicit_sensitivity(sys,reference;include_si_targets=true)
    for solver in (LMANCPSolver(:min),XLMASolver())
        r = equilibrate(sys,reference.problem;solver)
        sen = implicit_sensitivity(sys,r;include_si_targets=true)
        @test sen.certificate.status === ref.certificate.status
        @test sen.certificate.phase_status == ref.certificate.phase_status
        @test all(iszero,r.phase_moles[findall(!=(:active),r.phase_status)])
        exact = phase4a_sensitivity_matrix(sen)
        fd = phase4a_high_precision_difference(sys,r,sen.param_map)
        @test maximum(abs,exact-fd) < 1e-6
        @test maximum(abs,exact-phase4a_sensitivity_matrix(ref)) < 1e-6
    end
end

@testset "xLMA 200-cell deterministic batch" begin
    sys,problems = phase4a_batch_problems(200)
    serial = batch_solve(sys,problems;solver=XLMASolver(),threaded=false,ntasks=4)
    parallel = batch_solve(sys,problems;solver=XLMASolver(),threaded=true,ntasks=4)
    @test all(r -> r.converged,serial)
    @test all(phase4a_same_state(a,b) && isequal(a.last_step,b.last_step) && a.phase_switches==b.phase_switches for (a,b) in zip(serial,parallel))
    println("XLMA_BATCH ",Threads.nthreads()," threads ",count(r -> r.converged,serial),"/",length(serial))
end
