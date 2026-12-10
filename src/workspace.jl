"""Fixed ordering of equilibrium unknowns and their corresponding element, species, or phase indices."""
struct CoordinateLayout
    kinds::Vector{Symbol}
    indices::Vector{Int}
    fixed::Vector{Bool}
    mb::UnitRange{Int}
    cb::Int
    mu::Int
    ah2o::Int
    mh2o::Int
    mh::Int
    pp::UnitRange{Int}
    lg::UnitRange{Int}
    charge_element_idx::Int
    ncp_scale::Float64
    phase_scales::Vector{Float64}
    ncp::Symbol
end

CoordinateLayout(args::Vararg{Any,14}) = CoordinateLayout(args..., :fb)

Base.length(layout::CoordinateLayout) = length(layout.kinds)

"""Look up a coordinate by kind and target index. Return `nothing` if the coordinate was not compiled."""
function coordinate_index(layout::CoordinateLayout, kind::Symbol, index::Integer=1)
    return findfirst(i -> layout.kinds[i] === kind && layout.indices[i] == index, eachindex(layout.kinds))
end

struct _EquilibriumThermoCache
    tc::Float64
    patm::Float64
    species::Vector{Float64}
    phases::Vector{Float64}
end

"""Task-local numerical scratch space for aqueous state, phase equilibrium, and Pitzer calculations."""
struct EquilibriumWorkspace{T<:Real}
    species_logk::Vector{T}
    log10_gamma::Vector{T}
    log10_a::Vector{T}
    log10_m::Vector{T}
    molality::Vector{T}
    phase_logk::Vector{T}
    phase_si::Vector{T}
    pitzer_scratch::Union{Nothing,PitzerScratch{T}}
    pitzer_lg_calc::Union{Nothing,Vector{T}}
    thermo_cache::Union{Nothing,_EquilibriumThermoCache}
end

function EquilibriumWorkspace(sys::CompiledSystem, ::Type{T}=Float64; thermo_cache=nothing) where {T<:Real}
    n, p = nspecies(sys), nphases(sys)
    scratch = sys.pitzer_mode ? PitzerScratch{T}(sys) : nothing
    calculated = sys.pitzer_mode ? zeros(T, n) : nothing
    return EquilibriumWorkspace{T}(zeros(T, n), zeros(T, n), zeros(T, n), zeros(T, n), zeros(T, n),
                                   zeros(T, p), zeros(T, p), scratch, calculated, thermo_cache)
end
