"""面向储层温压域的原生 Julia 地球化学内核。当前为包骨架。"""
module GeoChem

include("database.jl")
include("subgraph.jl")
include("thermo.jl")
include("activity.jl")
include("workspace.jl")
include("residual.jl")
include("solver.jl")
include("sensitivity.jl")

end
