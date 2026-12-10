# Closed-system PEA: equilibrium inventory equals initial equilibrium inventory
# plus the stoichiometric amount released by the slow phases.
"""Abstract type for mineral surface models returning reactive area in square metres."""
abstract type AbstractSurfaceAreaModel end

"""
    ConstantArea(area)

Use a constant reactive surface area in m².
"""
struct ConstantArea{T<:Real} <: AbstractSurfaceAreaModel
    area::T
    function ConstantArea(area::T) where {T<:Real}
        isfinite(area) && area >= 0 || throw(ArgumentError("area must be finite and nonnegative"))
        return new{T}(area)
    end
end

"""
    MassProportionalArea(specific_area_m2_g, molar_mass_g_mol; seed_area=0)

Scale surface area with nonnegative stock in moles. Add the seed area in m² in the precipitation direction.
"""
struct MassProportionalArea{T<:Real} <: AbstractSurfaceAreaModel
    specific_area_m2_g::T
    molar_mass_g_mol::T
    seed_area::T
    function MassProportionalArea(s::Real, m::Real; seed_area=0.)
        all(v->isfinite(v) && v>=0,(s,seed_area)) && isfinite(m) && m>0 ||
            throw(ArgumentError("invalid mass-proportional area"))
        a,b,c=promote(s,m,seed_area)
        return new{typeof(a)}(a,b,c)
    end
end

"""
    ShrinkingCoreArea(area, n0; exponent=2/3, seed_area=0, eps_smooth=1e-15)

Scale the reference area in m² by a smoothed power of the molar stock fraction. A seed area can support precipitation at zero stock.
"""
struct ShrinkingCoreArea{T<:Real} <: AbstractSurfaceAreaModel
    area::T
    n0::T
    exponent::T
    seed_area::T
    eps_smooth::T
    function ShrinkingCoreArea(area::Real,n0::Real; exponent=2/3,seed_area=0.,eps_smooth=1e-15)
        all(v->isfinite(v) && v>0,(n0,exponent,eps_smooth)) &&
            all(v->isfinite(v) && v>=0,(area,seed_area)) || throw(ArgumentError("invalid shrinking core"))
        x=promote(area,n0,exponent,seed_area,eps_smooth)
        return new{typeof(first(x))}(x...)
    end
end

"""Area in m² at nonnegative inventory. Precipitation can use additional seed area."""
surface_area(m::ConstantArea,n;precipitating=false) = m.area+zero(n)
surface_area(m::MassProportionalArea,n;precipitating=false) =
    m.specific_area_m2_g*m.molar_mass_g_mol*max(zero(n),n)+(precipitating ? m.seed_area : zero(n))
function surface_area(m::ShrinkingCoreArea,n;precipitating=false)
    ratio=max(n,zero(n))/m.n0
    smooth=m.eps_smooth/m.n0
    # Algebraic cancellation is avoided close to zero.
    value = ratio <= smooth ? smooth^m.exponent*expm1(m.exponent*log1p(ratio/smooth)) :
                             (ratio+smooth)^m.exponent-smooth^m.exponent
    return m.area*value+(precipitating ? m.seed_area : zero(n))
end

"""Abstract type for mineral rate models. Net dissolution has positive sign and units of mol/s."""
abstract type AbstractRateLaw end

"""
    TSTMechanism(log_k25, Ea_kJ_mol; catalysts=(), p=1, q=1)

Define one transition-state mechanism. The base-10 reference rate is in mol/m²/s at 298.15 K. Supply catalyst species and their activity exponents as pairs, and affinity exponents as `p` and `q`.
"""
struct TSTMechanism{T<:Real,C<:Tuple}
    log_k25::T
    Ea_kJ_mol::T
    catalysts::C
    p::T
    q::T
    function TSTMechanism(log_k25::Real,Ea_kJ_mol::Real; catalysts=(),p=1.,q=1.)
        all(isfinite,(log_k25,Ea_kJ_mol,p,q)) && p>0 && q>0 ||
            throw(ArgumentError("invalid TST mechanism"))
        c=Tuple(String(k)=>v for (k,v) in catalysts)
        all(pair->isfinite(last(pair)),c) || throw(ArgumentError("invalid catalyst exponent"))
        vals=promote(log_k25,Ea_kJ_mol,p,q)
        return new{typeof(first(vals)),typeof(c)}(vals[1],vals[2],c,vals[3],vals[4])
    end
end

"""
    TSTRateLaw(mechanisms, area; allow_precipitation=true, precipitation_scale=1, affinity_smoothing=1e-12, names=())

Combine one or more TST mechanisms with a surface model. The precipitation multiplier applies only at supersaturation, and the smoothing width regularizes sublinear affinity powers near equilibrium.
"""
struct TSTRateLaw{M<:Tuple,A<:AbstractSurfaceAreaModel,T<:Real,N<:Tuple} <: AbstractRateLaw
    mechanisms::M
    area::A
    allow_precipitation::Bool
    precipitation_scale::T
    affinity_smoothing::T
    names::N
end
function TSTRateLaw(mechanisms,area::AbstractSurfaceAreaModel;allow_precipitation=true,
                    precipitation_scale=1.,affinity_smoothing=1e-12,names=())
    m=Tuple(mechanisms)
    !isempty(m) && all(x->x isa TSTMechanism,m) || throw(ArgumentError("expected TST mechanisms"))
    isfinite(precipitation_scale) && precipitation_scale>=0 &&
        isfinite(affinity_smoothing) && affinity_smoothing>0 || throw(ArgumentError("invalid TST options"))
    scale,smoothing=promote(precipitation_scale,affinity_smoothing)
    return TSTRateLaw(m,area,allow_precipitation,scale,smoothing,Tuple(names))
end

"""A native function f(n, state, tc, patm, params) returning mol/s of net dissolution."""
struct CustomRateLaw{F,P} <: AbstractRateLaw
    f::F
    params::P
    requires_pe::Bool
end
CustomRateLaw(f;params=nothing,requires_pe=false) = CustomRateLaw(f,params,requires_pe)

"""A kinetics parameter library with source metadata and mineral records indexed by normalized names and aliases."""
struct KineticsDatabase
    metadata::JSON3.Object
    minerals::Dict{String,JSON3.Object}
end
_kinetic_key(s) = replace(lowercase(strip(String(s))),'_'=>'-')
"""
    load_kinetics_db([path])

Load the supplied kinetics file, defaulting to the bundled PK2004 library. Return a `KineticsDatabase` with alias lookup.
"""
function load_kinetics_db(path=joinpath(@__DIR__,"..","database","kinetics_pk2004.json"))
    raw=JSON3.read(read(path,String))
    raw.schema_version==1 && raw.reference_temperature_K==298.15 ||
        throw(ArgumentError("unsupported kinetics database schema or reference temperature"))
    entries=Dict{String,JSON3.Object}()
    for row in raw.minerals, name in (row.name,row.aliases...)
        key=_kinetic_key(name)
        haskey(entries,key) && entries[key]!==row && throw(ArgumentError("ambiguous mineral alias $name"))
        entries[key]=row
    end
    return KineticsDatabase(raw,entries)
end
"""
    tst_rate_law(db, name; area=ConstantArea(1), kwargs...)

Build a `TSTRateLaw` from a mineral name or alias. Additional keywords configure the law's precipitation and affinity options.
"""
function tst_rate_law(db::KineticsDatabase,name;area=ConstantArea(1.),kwargs...)
    row=get(db.minerals,_kinetic_key(name),nothing)
    row===nothing && throw(ArgumentError("no PK2004 fit for $name"))
    mechanisms=Tuple(TSTMechanism(m.log_k25,m.Ea_kJ_mol;catalysts=pairs(m.catalysts),p=m.p,q=m.q)
                     for m in row.mechanisms)
    return TSTRateLaw(mechanisms,area;names=(row.name,row.aliases...),kwargs...)
end

"""Local equilibrium observables passed to native rate functions. Use the `kinetic_*` accessors to read activities, molalities, phase saturation, and certified pe."""
struct KineticState{T<:Real}
    system::CompiledSystem
    log10_activity::Vector{T}
    molality::Vector{T}
    phase_si::Vector{T}
    pe::Union{T,Nothing}
    mineral_index::Int
    reduced::Bool
end

function _state_species(s,name)
    i=species_index(s.system,String(name))
    i===nothing && throw(ArgumentError("catalyst species $name was not compiled"))
    if s.reduced && !iszero(s.system.master_dep[i,3])
        throw(_KineticFailure("catalyst $name depends on uncertified pe"))
    end
    return i
end
function _phase_pe_coefficient(sys,p)
    return sum(j->sys.phase_coeffs[j]*sys.master_dep[sys.phase_indices[j],3],
               sys.phase_offsets[p]:sys.phase_offsets[p+1]-1;init=0.)
end

"""
    kinetic_log_activity(state, name)

Return the base-10 activity of a compiled aqueous species.
"""
kinetic_log_activity(s::KineticState,name) = s.log10_activity[_state_species(s,name)]
"""
    kinetic_molality(state, name)

Return the molality in mol/kgw of a compiled aqueous species.
"""
kinetic_molality(s::KineticState,name) = s.molality[_state_species(s,name)]
"""
    kinetic_si(state[, phase])

Return the saturation index of the current mineral or a compiled phase selected by name or index.
"""
function kinetic_si(s::KineticState,p::Integer=s.mineral_index)
    s.reduced && abs(_phase_pe_coefficient(s.system,p))>1e-12 &&
        throw(_KineticFailure("phase saturation depends on uncertified pe"))
    return s.phase_si[p]
end
function kinetic_si(s::KineticState,name::AbstractString)
    i=phase_index(s.system,String(name))
    i===nothing && throw(ArgumentError("diagnostic phase $name was not compiled"))
    return kinetic_si(s,i)
end
"""
    kinetic_pe(state)

Return certified or prescribed pe. Throw when the equilibrium leaves pe unresolved.
"""
function kinetic_pe(s::KineticState)
    return s.pe===nothing ? throw(_KineticFailure("rate requires certified or prescribed pe")) : s.pe
end

# For q<1 only, regularize the singular derivative at zero affinity within an
# explicit, configurable neighbourhood in the dimensionless affinity.
@inline function _tst_affinity(si,m,smoothing)
    a=-expm1(log(10)*m.p*si)
    m.q==1 && return a
    if m.q<1 && abs(_primal_value(a))<smoothing
        t=a/smoothing
        return a*smoothing^(m.q-1)*((3-m.q)/2+(m.q-1)*t*t/2)
    end
    return iszero(_primal_value(a)) ? zero(a) : a*abs(a)^(m.q-1)
end

@inline _catalyst_log(s,name) = endswith(name,"(g)") ? kinetic_si(s,name) : kinetic_log_activity(s,name)

function _kinetic_potential(law::TSTRateLaw,n,state,tc,patm)
    si=kinetic_si(state)
    supersaturated=_primal_value(si)>0
    supersaturated && !law.allow_precipitation && return zero(n+si)
    tk=tc+273.15
    rate=zero(n+si+tc)
    for mechanism in law.mechanisms
        total=mechanism.log_k25+zero(rate)
        for (name,order) in mechanism.catalysts
            total+=order*_catalyst_log(state,name)
        end
        thermal=exp(-1000mechanism.Ea_kJ_mol/8.31446261815324*(inv(tk)-inv(298.15)))
        rate+=exp10(total)*thermal*_tst_affinity(si,mechanism,law.affinity_smoothing)
    end
    return surface_area(law.area,n;precipitating=supersaturated)*rate*
           (supersaturated ? law.precipitation_scale : one(rate))
end
function _kinetic_potential(law::CustomRateLaw,n,state,tc,patm)
    law.requires_pe && kinetic_pe(state)
    return law.f(n,state,tc,patm,law.params)+zero(n)
end

"""Net dissolution in mol/s; zero inventory suppresses dissolution."""
function kinetic_rate(law::AbstractRateLaw,n,state,tc,patm)
    r=_kinetic_potential(law,n,state,tc,patm)
    return _primal_value(n)<=0 && _primal_value(r)>0 ? zero(r) : r
end

"""
    KineticMineral(name, initial_moles, law)

Associate a diagnostic phase with its nonnegative initial inventory in moles and its net dissolution law.
"""
struct KineticMineral{L<:AbstractRateLaw}
    name::String
    initial_moles::Float64
    law::L
    function KineticMineral(name,amount,law::L) where {L<:AbstractRateLaw}
        isfinite(amount) && amount>=0 || throw(ArgumentError("invalid kinetic stock for $name"))
        return new{L}(String(name),Float64(amount),law)
    end
end

"""
    KineticProblem(base, minerals; solver=AdaptiveEquilibriumSolver())

Construct a closed PEA inventory from an extensive equilibrium problem and a collection of kinetic minerals. The base uses free pH, variable water mass, and a separate charge balance. Kinetic minerals are compiled for saturation diagnostics and excluded from active equilibrium phases.
"""
struct KineticProblem{M<:Tuple,S<:AbstractEquilibriumSolver}
    base::ExtensiveProblem{Float64}
    minerals::M
    phase_indices::Vector{Int}
    stoichiometry::Matrix{Float64}
    initial_moles::Vector{Float64}
    initial_inventory::Vector{Float64}
    total_inventory::Vector{Float64}
    solver::S
end

function _kinetic_phase_index(sys,m)
    names = m.law isa TSTRateLaw ? (m.name,m.law.names...) : (m.name,)
    for name in names
        matches=findall(p->_kinetic_key(p)==_kinetic_key(name),sys.phase_names)
        length(matches)==1 && return only(matches)
        length(matches)>1 && throw(ArgumentError("ambiguous kinetic phase $name"))
    end
    throw(ArgumentError("kinetic phase $(m.name) must be compiled for SI diagnostics"))
end

function KineticProblem(base::ExtensiveProblem{Float64},minerals;solver=AdaptiveEquilibriumSolver())
    ms=Tuple(minerals)
    !isempty(ms) || throw(ArgumentError("expected at least one kinetic mineral"))
    !base.fixed_pH && !base.fixed_water_mass && iszero(base.charge_element_idx) ||
        throw(ArgumentError("closed PEA requires free pH, variable water and separate charge balance"))
    sys=base.system
    ids=[_kinetic_phase_index(sys,m) for m in ms]
    allunique(ids) || throw(ArgumentError("duplicate kinetic phase"))
    any(base.phase_active_mask[ids]) && throw(ArgumentError("a kinetic phase cannot also be an enabled equilibrium phase"))
    # Verify electroneutral formula units using the balancing aqueous reaction.
    for p in ids
        charge=sum(j->sys.phase_coeffs[j]*sys.species_charge[sys.phase_indices[j]],
                   sys.phase_offsets[p]:sys.phase_offsets[p+1]-1;init=0.)
        abs(charge)<=1e-9 || throw(ArgumentError("kinetic mineral reaction does not conserve charge"))
    end
    st=vcat(sys.phase_elem[:,ids],transpose(sys.phase_o[ids]),
            transpose(sys.phase_q[ids]),zeros(1,length(ids)))
    n=Float64[m.initial_moles for m in ms]
    b=vcat(base.b_elements,base.B_O,base.B_H2O,base.Q_target)
    return KineticProblem(base,ms,ids,st,n,b,b+st*n,solver)
end

struct _KineticFailure <: Exception
    msg::String
end
Base.showerror(io::IO,e::_KineticFailure)=print(io,e.msg)

"""Counters for equilibrium calls, Newton work, accepted and rejected time steps, Jacobians, and finite-difference fallbacks within one kinetic calculation."""
Base.@kwdef mutable struct KineticStatistics
    equilibrium_calls::Int = 0
    newton_iterations::Int = 0
    accepted_steps::Int = 0
    rejected_steps::Int = 0
    jacobian_evaluations::Int = 0
    fd_fallbacks::Int = 0
end

struct _KineticWorkspace{S}
    equilibrium::EquilibriumWorkspace{Float64}
    solver_workspace::S
    stats::KineticStatistics
end
function _KineticWorkspace(k)
    ws=_solver_workspace(k.solver,k.base.system)
    aq=ws isa EquilibriumWorkspace{Float64} ? ws : EquilibriumWorkspace(k.base.system)
    return _KineticWorkspace(aq,ws,KineticStatistics())
end

_inventory(k,n)=k.initial_inventory+k.stoichiometry*(k.initial_moles-n)
function _inventory_problem(k,b)
    sys=k.base.system
    m=nelements(sys)
    return _rebuild_problem(sys,k.base;b_elements=b[1:m],B_O=b[m+1],B_H2O=b[m+2],Q_target=b[m+3])
end

function _rates_at(k,n,r,x,workspace,potential)
    sys=k.base.system
    evaluate_state!(workspace,x,r.problem,sys,r.layout)
    pe=r.pe_status in (:identified,:prescribed) ? -x[r.layout.mh] : nothing
    # A prescribed pe uses a fixed coordinate; its inventory tangent is zero.
    f=potential ? _kinetic_potential : kinetic_rate
    return [f(m.law,n[i],KineticState(sys,workspace.log10_a,workspace.molality,
               workspace.phase_si,pe,k.phase_indices[i],r.pe_status===:unresolved),
               r.problem.tc,r.problem.patm) for (i,m) in enumerate(k.minerals)]
end

function _kinetic_eval(k,n,b,start,w,potential)
    all(x->isfinite(x) && x>=0,n) || throw(_KineticFailure("negative or nonfinite kinetic inventory"))
    r=equilibrate(k.base.system,_inventory_problem(k,b);solver=k.solver,x0=start,ws=w.solver_workspace)
    w.stats.equilibrium_calls+=1
    r.converged || throw(_KineticFailure("PEA: "*r.infeasible_reason))
    rates=_rates_at(k,n,r,r.x,w.equilibrium,potential)
    all(isfinite,rates) || throw(_KineticFailure("nonfinite kinetic rate"))
    return (;rates,equilibrium=r,inventory=b)
end

function _perturbation(f,v,i,h,base,nonnegative)
    lo,hi=copy(v),copy(v)
    function sample(x)
        try
            return f(x)
        catch err
            err isa _KineticFailure || rethrow()
            return nothing
        end
    end
    one_side=nothing
    for _ in 1:8
        hi[i]=v[i]+h
        lo[i]=v[i]-h
        up=sample(hi)
        down=nonnegative && lo[i]<0 ? nothing : sample(lo)
        if up!==nothing && down!==nothing
            return (up-down)/(2h)
        elseif up!==nothing
            one_side=(up-base)/h
            nonnegative && lo[i]<0 && return one_side
        elseif down!==nothing
            one_side=(base-down)/h
        end
        h/=2
    end
    one_side!==nothing && return one_side
    throw(_KineticFailure("no admissible finite difference for kinetic coordinate $i"))
end

function _kinetic_fd(k,n,v,w,potential,need_inventory)
    r=v.equilibrium
    f(x)=_kinetic_eval(k,x,_inventory(k,x),r.x,w,potential).rates
    a=hcat((_perturbation(f,n,i,max(1e-9,abs(n[i])*1e-6),v.rates,true) for i in eachindex(n))...)
    need_inventory || return a,nothing
    b=v.inventory
    sys=k.base.system
    g(x)=_kinetic_eval(k,n,x,r.x,w,potential).rates
    d=hcat((_perturbation(g,b,i,max(1e-9,min(1e-7,abs(b[i])*1e-7)),v.rates,i<=nelements(sys)+1)
            for i in eachindex(b))...)
    return a,d
end

function _kinetic_jacobian(k,n,v,w,method,potential,need_inventory)
    w.stats.jacobian_evaluations+=1
    r=v.equilibrium
    sys=k.base.system
    if method===:analytic
        sen=implicit_sensitivity(sys,r;include_Q_target=true)
        if sen.certificate.smooth
            q=length(n)
            function local_rate(z)
                x=view(z,q+1:length(z))
                return _rates_at(k,view(z,1:q),r,x,EquilibriumWorkspace(sys,eltype(z)),potential)
            end
            grad=ForwardDiff.jacobian(local_rate,vcat(n,r.x))
            map=sen.param_map
            columns=vcat(collect(map.b_elements),map.B_O,map.B_H2O,map.Q_target)
            source=grad[:,q+1:end]*sen.dx_du[:,columns]
            return grad[:,1:q]-source*k.stoichiometry,source,sen.certificate.status
        end
        w.stats.fd_fallbacks+=1
        a,d=_kinetic_fd(k,n,v,w,potential,need_inventory)
        return a,d,Symbol("fd_",sen.certificate.status)
    elseif method===:finite_difference
        a,d=_kinetic_fd(k,n,v,w,potential,need_inventory)
        return a,d,:finite_difference
    end
    throw(ArgumentError("kinetic Jacobian method must be :analytic or :finite_difference"))
end

"""Return signed rate, total stock Jacobian and independent equilibrium-inventory tangent.

Inventory columns are element pools in compiled order, oxygen, H−2O and charge.
The PEA solve uses Float64; ForwardDiff operates on local state and mineral rates.
At a degenerate fast-phase boundary, the returned status identifies the local FD fallback.
"""
function kinetic_rates_and_jacobian(k::KineticProblem,n=k.initial_moles; x0=nothing,method=:analytic)
    length(n)==length(k.initial_moles) || throw(DimensionMismatch("kinetic stock size"))
    stock=Float64.(n)
    w=_KineticWorkspace(k)
    v=_kinetic_eval(k,stock,_inventory(k,stock),x0,w,false)
    a,d,status=_kinetic_jacobian(k,stock,v,w,method,false,true)
    all(isfinite,a) && all(isfinite,d) || throw(_KineticFailure("nonfinite kinetic tangent"))
    return (;v.rates,v.equilibrium,dr_dn=a,dr_db_eq=d,status,stock_boundary=map(iszero,stock),statistics=w.stats)
end
