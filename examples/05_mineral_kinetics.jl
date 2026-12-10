using GeoChem
using Printf

database = load_database(:phreeqc)
phases = ["Calcite", "Albite", "Kaolinite", "CO2(g)"]
totals = Dict("Na"=>0.7, "Cl"=>0.7, "C(4)"=>0.08, "Ca"=>0.003, "Al"=>2e-5, "Si"=>1e-4)
system = compile_system(database; elements=sort!(collect(keys(totals))), phases, redox_mode=:nonredox)
brine = speciate(system, totals; tc=60.0, patm=100.0, pH=4.0)
brine.converged || error(brine.infeasible_reason)
closed = add_reaction(brine, system, Dict{String,Float64}())
rates = load_kinetics_db()
minerals = (
    KineticMineral("Calcite", 0.08, tst_rate_law(rates, "Calcite"; area=ConstantArea(0.03))),
    KineticMineral("Albite", 0.1, tst_rate_law(rates, "Albite"; area=ConstantArea(1.0))),
    KineticMineral("Kaolinite", 0.0, tst_rate_law(rates, "Kaolinite";
        area=MassProportionalArea(0.0, 258.16; seed_area=0.25))),
)
# The listed minerals and CO₂ are SI diagnostics, with no instantaneous phase transfer.
problem = KineticProblem(closed, minerals)
result = integrate_kinetics(problem, (0.0, 1e8); solver=KineticSolver(method=:bdf2),
    saveat=(0.1, 10.0, 1e3, 1e5, 1e7))
println("      time s         pH      Calcite mol       Albite mol    Kaolinite mol")
for (i, time) in enumerate(result.time)
    @printf("%12.2e %10.6f %16.8e %16.8e %16.8e\n",
        time, result.equilibria[i].pH, result.moles[:, i]...)
end
@printf("Maximum inventory balance residual %.3e mol\n", result.max_balance_mol)
result.moles[3, end] > 0 || error("Kaolinite did not nucleate")
