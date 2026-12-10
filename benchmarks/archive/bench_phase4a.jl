using GeoChem
using LinearAlgebra
using Printf

include(joinpath(@__DIR__,"..","..","test","phase4a_helpers.jl"))

function timed_batch(label, run_batch, count)
    GC.gc()
    result = nothing
    elapsed = @elapsed result = run_batch()
    @printf("%-25s %10.3f s %13.1f cells/s\n", label, elapsed, count/elapsed)
    return result,elapsed
end

function check_grid_solve(results)
    bad = findall(r -> !r.converged,results)
    isempty(bad) || error("$(length(bad)) grid cells failed to converge. First index: $(first(bad))")
end

function implicit_alloc(sys,res,work)
    implicit_sensitivity(sys,res;ws=work)
    return @allocated implicit_sensitivity(sys,res;ws=work)
end

function benchmark_implicit()
    println("\nRepresentative systems     implicit μs   central FD μs      speedup    alloc B")
    cases = (
        ("PHREEQC 01", ()->phase4a_mineral_case(:gypsum)),
        ("PHREEQC 10", ()->phase4a_mineral_case(:calcite)),
        ("Pitzer 3 m NaCl", ()->phase4a_brine_case(false)),
        ("Pitzer mixed", ()->phase4a_brine_case(true)),
        ("Fe free pe", ()->begin
            sys = phase4a_iron_system()
            (sys,phase4a_iron_case(sys,1e-3))
        end),
    )
    for (label,make) in cases
        sys,res = make()
        res.converged || error("Single-point benchmark failed to converge: $label")
        map = SensitivityParamMap(sys)
        work = SensitivityWorkspace(sys,res.layout,map)
        implicit_sensitivity(sys,res;ws=work).certificate.smooth || error("Single-point benchmark is not differentiable: $label")
        phase4a_finite_difference(sys,res,map;richardson=false)
        bytes = implicit_alloc(sys,res,work)
        n_ad,n_fd = 320,20
        ad = (@elapsed for _ in 1:n_ad
            implicit_sensitivity(sys,res;ws=work)
        end) * 1e6/n_ad
        fd = (@elapsed for _ in 1:n_fd
            phase4a_finite_difference(sys,res,map;richardson=false)
        end) * 1e6/n_fd
        @printf("%-24s %12.2f %15.2f %11.2fx %10d\n",label,ad,fd,fd/ad,bytes)
    end
end

function main(count)
    count > 0 || error("Grid cell count must be positive")
    # Julia tasks provide parallelism across cores. Each cell uses single-threaded BLAS for its small matrices.
    BLAS.set_num_threads(1)
    workers = Threads.nthreads()
    sys,problems = phase4a_batch_problems(count)
    warm = problems[1:min(count,max(workers,12))]
    for parallel in (false,true)
        r = batch_solve(sys,warm;threaded=parallel,ntasks=workers)
        batch_sensitivity(sys,r;threaded=parallel,ntasks=workers)
    end
    println("PHASE4A cells=",count," julia_threads=",workers," blas_threads=",BLAS.get_num_threads())
    serial, t0 = timed_batch("solve · serial", ()->batch_solve(sys,problems;threaded=false,ntasks=1),count)
    check_grid_solve(serial)
    parallel, t1 = timed_batch("solve · task-parallel",
                              ()->batch_solve(sys,problems;threaded=true,ntasks=workers),count)
    check_grid_solve(parallel)
    plain, s0 = timed_batch("sensitivity · serial",
                            ()->batch_sensitivity(sys,serial;threaded=false,ntasks=1),count)
    batched, s1 = timed_batch("sensitivity · parallel",
                              ()->batch_sensitivity(sys,parallel;threaded=true,ntasks=workers),count)
    n_certified = Base.count(s -> s.certificate.smooth,batched)
    @assert all(i -> isequal(plain[i].dW_du,batched[i].dW_du) &&
                     isequal(serial[i].x,parallel[i].x),eachindex(serial))
    @printf("solve speedup %.3fx | sensitivity speedup %.3fx | certified %d/%d\n",
            t0/t1,s0/s1,n_certified,count)
    benchmark_implicit()
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(isempty(ARGS) ? 10_000 : parse(Int,only(ARGS)))
end
