"""面向储层温压域的原生 Julia 地球化学内核。"""
module GeoChem

using JSON3

export Database, SpeciesRecord, PhaseRecord, PitzerParamRecord, CompiledSystem
export load_database, compile_system, parse_formula_strict
export nspecies, nphases, nelements, species_index, phase_index

include("database.jl")
include("subgraph.jl")
include("thermo.jl")
include("activity.jl")
include("workspace.jl")
include("residual.jl")
include("solver.jl")
include("sensitivity.jl")

end
