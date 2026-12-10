@testset "Batch solver interface edge cases" begin
    sys = compile_system(load_database(:phreeqc); elements=["Na","Cl"])
    @test isempty(batch_solve(sys,ExtensiveProblem{Float64}[]))
    @test isempty(batch_sensitivity(sys,EquilibriumResult[]))
    @test_throws ArgumentError batch_solve(sys,ExtensiveProblem{Float64}[];ntasks=0)
end

function phase4a_same_state(a,b)
    return a.converged == b.converged && a.infeasible == b.infeasible &&
           a.iterations == b.iterations && a.pe_status === b.pe_status &&
           all(isequal.((a.x,a.mass_water,a.pH,a.molality,a.phase_moles),
                        (b.x,b.mass_water,b.pH,b.molality,b.phase_moles)))
end

@testset "Bitwise serial and parallel agreement across a thousand cells" begin
    n = 1000
    sys,problems = phase4a_batch_problems(n)
    serial = batch_solve(sys,problems;threaded=false,ntasks=4)
    parallel = Vector{EquilibriumResult}(undef,n)
    @test batch_solve!(parallel,sys,problems;threaded=true,ntasks=4) === parallel
    @test all(r -> r.converged,serial) && all(r -> r.converged,parallel)
    @test all(i -> phase4a_same_state(serial[i],parallel[i]),1:n)
    @test any(r -> all(iszero,r.phase_moles),serial)
    @test any(r -> r.phase_moles[1] > 0,serial) && any(r -> r.phase_moles[2] > 0,serial)
    serial_sen = batch_sensitivity(sys,serial;threaded=false,ntasks=4)
    parallel_sen = batch_sensitivity(sys,parallel;threaded=true,ntasks=4)
    @test all(i -> serial_sen[i].certificate.status === parallel_sen[i].certificate.status &&
                   isequal(serial_sen[i].dW_du,parallel_sen[i].dW_du),1:n)
    @test count(s -> s.certificate.smooth,serial_sen) > 950
    @test all(i -> serial[i].molality !== serial[i+1].molality &&
                   serial_sen[i].dmoles_du !== serial_sen[i+1].dmoles_du,1:n-1)
    starts = [r.x for r in serial[1:6]]
    explicit = batch_solve(sys,problems[1:6]; x0s=starts,threaded=true,ntasks=3)
    @test all(r -> r.converged,explicit) && all(i -> starts[i] == serial[i].x,eachindex(starts))
    warm = batch_solve(sys,problems[1:15];threaded=true,ntasks=4,warm_start_in_chunk=true)
    @test all(r -> r.converged,warm)
    @test all(i -> abs(warm[i].pH-serial[i].pH) < 1e-7,eachindex(warm))
    println("BATCH_REPRODUCIBLE ",n," threads=",Threads.nthreads(),
            " converged=",count(r -> r.converged,parallel),
            " smooth=",count(s -> s.certificate.smooth,parallel_sen))
end
