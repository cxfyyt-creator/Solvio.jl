"""Pure Julia geochemical equilibrium, certified implicit sensitivities, and closed mineral kinetics."""
module GeoChem

using JSON3
using LinearAlgebra
import ForwardDiff

export Database, SpeciesRecord, PhaseRecord, PitzerParamRecord, CompiledSystem
export load_database, compile_system, parse_formula_strict
export nspecies, nphases, nelements, species_index, phase_index
export water_density, water_dielectric, debye_huckel_params, eval_analytic_logk
export calc_species_logk!, calc_phase_logk!, PitzerScratch
export calc_standard_activity!, calc_llnl_activity!, calc_pitzer_activity!, calc_activity!, aqueous_water_activity

export CoordinateLayout, coordinate_index, EquilibriumWorkspace, ExtensiveProblem
export pr_pure_fugacity_coeff, gas_equilibrium_si_target, evaluate_state!, residual!, physical_convergence_check
export AbstractEquilibriumSolver, LMANCPSolver, XLMASolver, EquilibriumResult, equilibrate, speciate
export AdaptiveEquilibriumSolver, AdaptiveDiagnostics
export with_phases, with_tp, add_reaction, mix_problems, batch_solve!, batch_solve
export SensitivityParamMap, param_index, SensitivityWorkspace, DifferentiabilityCertificate
export SensitivityResult, implicit_sensitivity, coupled_extensive_sensitivities, batch_sensitivity
export AbstractSurfaceAreaModel, ConstantArea, MassProportionalArea, ShrinkingCoreArea, surface_area
export AbstractRateLaw, TSTMechanism, TSTRateLaw, CustomRateLaw, KineticsDatabase, load_kinetics_db, tst_rate_law
export KineticState, kinetic_log_activity, kinetic_molality, kinetic_si, kinetic_pe, kinetic_rate
export KineticProblem, KineticMineral, KineticSolver, KineticResult, KineticStatistics
export kinetic_rates_and_jacobian, integrate_kinetics

include("database.jl")
include("subgraph.jl")
include("thermo.jl")
include("activity.jl")
include("workspace.jl")
include("residual.jl")
include("solver.jl")
include("solver_xlma.jl")
include("solver_adaptive.jl")
include("sensitivity.jl")
include("kinetics.jl")
include("kinetic_integrator.jl")

end
