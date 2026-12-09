using ForwardDiff
using Serialization: serialize

const _SOLVER_DB = load_database(:phreeqc)

function solver_snapshot_bytes(result, problem)
    io = IOBuffer()
    serialize(io, (result, problem))
    return take!(io)
end

function solver_test_system()
    compile_system(_SOLVER_DB; elements=["Ca","S(6)"], phases=["Gypsum","Anhydrite"],
                   redox_mode=:free)
end

@testset "LMA-NCP 水相、相平衡和纯过程" begin
    sys = solver_test_system()
    sol = speciate(sys, Dict{String,Float64}(); pH=7., pe=4.)
    @test sol.converged
    before = solver_snapshot_bytes(sol, sol.problem)
    prob = with_phases(sol, sys, Dict("Gypsum"=>(target_si=0.,initial_mol=1.),
                                      "Anhydrite"=>(target_si=0.,initial_mol=1.)))
    r = equilibrate(sys, prob)
    @test r.converged
    @test r.pe_status === :unresolved && r.pe_final === nothing
    @test 0.95 < r.mass_water < 0.98
    @test r.phase_moles[1] > 1.9 && abs(r.phase_moles[2]) < 1e-10
    @test physical_convergence_check(r.x, r.problem, sys, r.layout, EquilibriumWorkspace(sys))
    @test_throws ArgumentError add_reaction(sol, sys, Dict("Ca"=>-1.))
    @test solver_snapshot_bytes(sol, sol.problem) == before
    for water in (-1., 1e-12)
        bad = ExtensiveProblem(sys; b_elements=prob.b_elements, B_O=prob.B_O,
                               B_H2O=prob.B_H2O, mass_water_prescribed=water)
        failed = equilibrate(sys, bad)
        @test !failed.converged && failed.infeasible
    end
end

function solver_residual_allocation(r, x, prob, sys, layout, ws)
    residual!(r, x, prob, sys, layout, ws)
    return @allocated residual!(r, x, prob, sys, layout, ws)
end

@testset "常规、Pitzer 配分和残差零分配" begin
    base = solver_test_system()
    brine = load_database(:pitzer)
    na = compile_system(brine; elements=["Na","Cl"])
    mixed = compile_system(brine; elements=["Ca","Na","Cl","S(6)"])
    brines = (
        (na, Dict("Na"=>3., "Cl"=>3.)),
        (mixed, Dict("Ca"=>0.4, "Na"=>1.1, "Cl"=>1.4, "S(6)"=>0.25)),
    )
    results = []
    for (sys, amounts) in brines
        r = speciate(sys, amounts)
        @test r.converged && physical_convergence_check(r.x,r.problem,sys,r.layout,EquilibriumWorkspace(sys))
        @test all(i -> isapprox(sum(sys.elem_matrix[i,j]*r.molality[j] for j in 1:nspecies(sys)),
                                amounts[sys.elements[i] == "S(+6)" ? "S(6)" : sys.elements[i]]; atol=2e-11),
                  eachindex(sys.elements))
        dissolved = calc_activity!(zeros(nspecies(sys)), sys, r.molality, r.ionic_strength, 25., 1.)
        @test abs(dissolved - r.water_activity) < 1e-10
        push!(results, r)
    end
    @test abs(results[1].water_activity - 0.89318) < 1e-4
    water = speciate(base, Dict{String,Float64}(); pe=4.)
    mineral = equilibrate(base, with_phases(water,base,Dict("Gypsum"=>(0.,1.),"Anhydrite"=>(0.,1.))))
    for (name,result) in (("standard",mineral), ("pitzer",results[2]))
        sys, x, prob, layout = result.system, result.x, result.problem, result.layout
        warm = solver_residual_allocation(zeros(length(x)), x, prob, sys, layout, EquilibriumWorkspace(sys))
        dual = [ForwardDiff.Dual(v,0.2) for v in x]
        bytes_dual = solver_residual_allocation(similar(dual), dual, prob, sys, layout,
                                                EquilibriumWorkspace(sys,eltype(dual)))
        @test warm == bytes_dual == 0
        println("RESIDUAL_ALLOC_BYTES ", name, " ", (warm,bytes_dual))
    end
    @test isfinite(ForwardDiff.derivative(a -> GeoChem._fb_residual(a, zero(a)),0.))
end

@testset "PR 气相、外部广延量 AD 和不可行守卫" begin
    sys = compile_system(_SOLVER_DB; elements=["Ca","C"], phases=["Calcite","CO2(g)"],redox_mode=:free)
    water = speciate(sys,Dict{String,Float64}(); pe=4.)
    prob = with_phases(water,sys,Dict("Calcite"=>(0.,10.),"CO2(g)"=>(-2.,10.)))
    r = equilibrate(sys,prob)
    @test r.converged
    @test abs(r.phase_si[phase_index(sys,"CO2(g)")] + 2.0000240436239) < 1e-9
    @test 7.28 < r.pH < 7.31
    @test isfinite(ForwardDiff.derivative(t -> gas_equilibrium_si_target(sys,phase_index(sys,"CO2(g)"),-2.,t),25.))
    f(b) = begin
        p = ExtensiveProblem(sys; b_elements=b, B_O=prob.B_O, B_H2O=prob.B_H2O,
                             Q_target=prob.Q_target,si_targets=prob.si_inputs,
                             mass_water_prescribed=prob.mass_water_prescribed, phase_start=prob.phase_start)
        ws = EquilibriumWorkspace(sys, eltype(b))
        residual!(zeros(eltype(b), length(r.x)), r.x, p, sys, r.layout, ws)
    end
    derivative = ForwardDiff.jacobian(f,prob.b_elements)
    @test derivative[1:2,:] == [-1. 0.; 0. -1.]
    no_water = equilibrate(sys,ExtensiveProblem(sys; B_O=0.,phase_active_mask=falses(nphases(sys))))
    @test !no_water.converged && no_water.infeasible
    reverse_system = compile_system(_SOLVER_DB; elements=["Ca","C"], phases=["CO2(g)","Calcite"],redox_mode=:free)
    @test_throws ArgumentError with_tp(r,reverse_system; tc=30.,patm=1.)
    @test_throws ArgumentError with_tp(r.problem,reverse_system; tc=30.,patm=1.)
    split = compile_system(_SOLVER_DB; elements=["Fe(2)"], redox_mode=:nonredox)
    @test_throws ArgumentError speciate(split,Dict("Fe(+3)"=>0.001))
end

@testset "自由 pe 的可辨识性与多初值" begin
    db = _SOLVER_DB
    salt = compile_system(db; elements=["Na","Cl"],redox_mode=:free)
    salt_r = speciate(salt,Dict("Na"=>0.1,"Cl"=>0.1))
    salt_q = equilibrate(salt,add_reaction(salt_r,salt,Dict{String,Float64}()))
    @test salt_q.converged && salt_q.pe_status === :unresolved && salt_q.pe_final === nothing
    @test salt_r.pe_input === nothing && salt_r.pe_guess == 4.
    sys = compile_system(db; elements=["Fe(+2)","Fe(+3)","Cl"],redox_mode=:free)
    @test_throws ArgumentError speciate(sys,Dict("Fe"=>1e-3,"Cl"=>2.5e-3))
    init = speciate(sys,Dict("Fe(+2)"=>5e-4,"Fe(+3)"=>5e-4,"Cl"=>2.5e-3); pH=5.,pe=4.)
    @test init.converged && init.pe_status === :identified
    problem = add_reaction(init,sys,Dict{String,Float64}())
    certified = Float64[]
    for seed in (-5.,0.,4.,8.,10.)
        x = copy(init.x)
        x[init.layout.mh] = -seed
        result = equilibrate(sys,problem; x0=x)
        @test result.converged && result.pe_status === :identified
        @test result.pe_guess == seed && result.pe_err_bound <= 1e-4
        result.pe_final === nothing || push!(certified,result.pe_final)
    end
    @test length(certified) == 5
    if length(certified) == 5
        @test maximum(certified) - minimum(certified) < 1e-7
        println("FREE_PE_MULTISTART=",certified)
    end
end
