using GeoChem
using Printf

function main()
    system = compile_system(load_database(:phreeqc);
        elements=["Ca", "C(4)"], phases=["Calcite", "CO2(g)"], redox_mode=:nonredox)
    water = speciate(system, Dict("Ca"=>0.001, "C(4)"=>0.001))
    water.converged || error(water.infeasible_reason)
    feed = with_phases(water, system, Dict("Calcite"=>(0.0, 1.0), "CO2(g)"=>(0.0, 10.0)))
    problems = vec([with_tp(feed, system; tc, patm) for tc in range(25.0, 100.0; length=12),
        patm in range(10.0, 100.0; length=12)])
    solver = AdaptiveEquilibriumSolver()

    results = batch_solve(system, problems; solver)
    batch_sensitivity(system, results)
    solve_time = @elapsed results = batch_solve(system, problems; solver)
    all(r -> r.converged, results) || error("A grid cell failed")
    derivative_time = @elapsed derivatives = batch_sensitivity(system, results)

    # Measure one preallocated residual separately from result-producing batch APIs.
    sample = first(results)
    workspace = EquilibriumWorkspace(system)
    residual = similar(sample.x)
    residual!(residual, sample.x, sample.problem, system, sample.layout, workspace)
    residual_bytes = @allocated residual!(residual, sample.x, sample.problem, system, sample.layout, workspace)
    @printf("%d cells, %d Julia threads, %d certified derivatives\n",
        length(results), Threads.nthreads(), count(d -> d.certificate.smooth, derivatives))
    @printf("Equilibrium %.3f s (%.0f cells/s), implicit sensitivity %.3f s (%.0f cells/s)\n",
        solve_time, length(results) / solve_time, derivative_time, length(results) / derivative_time)
    @printf("Warmed residual! allocation %d B\n", residual_bytes)
end

main()
