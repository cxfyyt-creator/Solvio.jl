using GeoChem
using Printf

# The CO₂ reservoir target is log₁₀(partial pressure in atm). GeoChem applies
# the pure-fluid Peng–Robinson coefficient and the aqueous/mineral pressure corrections.
system = compile_system(load_database(:phreeqc);
    elements=["Na", "Cl", "Ca", "C(4)"], phases=["Calcite", "CO2(g)"], redox_mode=:nonredox)
brine = speciate(system, Dict("Na"=>0.7, "Cl"=>0.7, "Ca"=>0.002, "C(4)"=>0.002);
    tc=100.0, patm=100.0, pH=7.0)
brine.converged || error(brine.infeasible_reason)
problem = with_phases(brine, system, Dict("Calcite"=>(0.0, 1.0), "CO2(g)"=>(2.0, 10.0)))
result = equilibrate(system, problem; solver=AdaptiveEquilibriumSolver())
result.converged || error(result.infeasible_reason)

# Oxygen has its own balance, so aqueous CO₂ marks the inorganic carbon pool.
co2 = species_index(system, "CO2")
carbon = only(findall(!iszero, view(system.elem_matrix, :, co2)))
calcite = phase_index(system, "Calcite")
balance = system.elem_matrix * result.moles + system.phase_elem * result.phase_moles
println("Calcite–CO₂ brine at 100 °C and 100 atm")
@printf("pH %.6f   dissolved inorganic carbon %.6e mol/kgw\n", result.pH, sum(system.elem_matrix[carbon, :] .* result.molality))
@printf("Calcite change %+.6e mol   maximum element balance residual %.3e mol\n",
    result.phase_moles[calcite] - 1.0, maximum(abs, balance - problem.b_elements))
