using GeoChem
using Printf

mineral_names = ["Gypsum", "Anhydrite", "Halite"]
system = compile_system(load_database(:pitzer);
    elements=["Na", "Cl", "Ca", "S(6)"], phases=mineral_names, redox_mode=:nonredox)
brine = speciate(system, Dict("Na"=>4.2, "Cl"=>4.2, "Ca"=>0.005, "S(6)"=>0.005); tc=60.0)
brine.converged || error(brine.infeasible_reason)
# Gypsum starts with a seed stock. Anhydrite and halite can precipitate from zero.
feed = with_phases(brine, system, Dict("Gypsum"=>(0.0, 0.15), "Anhydrite"=>(0.0, 0.0), "Halite"=>(0.0, 0.0)))
indices = [phase_index(system, name) for name in mineral_names]
function show_evaporation(system, feed, indices)
    last_state = nothing
    println("Pitzer brine evaporation at 60 °C")
    println("Removed H₂O   Water kg   I mol/kgw       a_w    ΔGypsum mol   ΔAnhydrite mol    ΔHalite mol")
    for removed in (0.0, 12.0, 24.0, 32.0)
        # Each dose is the total removed from the feed.
        problem = add_reaction(feed, system, "H2O"=>-removed)
        result = equilibrate(system, problem; solver=AdaptiveEquilibriumSolver(), x0=last_state)
        result.converged || error(result.infeasible_reason)
        last_state = result.x
        changes = result.phase_moles[indices] - feed.phase_start[indices]
        @printf("%11.1f %10.5f %11.5f %9.6f  %+13.6e   %+14.6e   %+12.6e\n",
            removed, result.mass_water, result.ionic_strength, result.water_activity, changes...)
    end
end

show_evaporation(system, feed, indices)
