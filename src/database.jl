"""A weighted reference to a named expression in a logK record."""
struct NamedLogKTerm
    name::String
    coefficient::Float64
end

"""Species type, thermodynamic parameters, and stoichiometry on both sides of the forward reaction. Enthalpy is in kJ/mol."""
struct SpeciesRecord
    name::String
    kind::Symbol
    charge::Float64
    dha::Float64
    dhb::Float64
    gflag::Int
    logk_25C::Float64
    delta_h::Float64
    analytic_coeffs::Vector{Float64}
    reaction_reactants::Dict{String,Float64}
    reaction_products::Dict{String,Float64}
    mole_balance::Dict{String,Float64}
    vm::Vector{Float64}
    vm_units::String
    add_logk::Vector{NamedLogKTerm}
    is_master::Bool
    llnl_gflag::UInt8
end

function SpeciesRecord(name, kind, charge, dha, dhb, gflag, logk, enthalpy, analytic,
                       reactants, products, mole_balance, vm, vm_units, terms, is_master)
    return SpeciesRecord(name, kind, charge, dha, dhb, gflag, logk, enthalpy, analytic,
                         reactants, products, mole_balance, vm, vm_units, terms, is_master, 0x00)
end

"""Phase formula, thermodynamic parameters, and net aqueous stoichiometry, with positive coefficients for products."""
struct PhaseRecord
    name::String
    formula::String
    logk_25C::Float64
    delta_h::Float64
    analytic_coeffs::Vector{Float64}
    aqueous_stoich::Dict{String,Float64}
    t_c::Float64
    p_c::Float64
    omega::Float64
    vm::Float64
end

"""Pitzer parameter type, interacting species, and temperature coefficients."""
struct PitzerParamRecord
    typ::String
    species::Vector{String}
    coeffs::Vector{Float64}
end

"""PHREEQC LLNL B-dot temperature table and Drummond CO₂ coefficients."""
struct LLNLActivityParameters
    temperatures::Vector{Float64}
    dh_a::Vector{Float64}
    dh_b::Vector{Float64}
    bdot::Vector{Float64}
    co2_coefs::NTuple{5,Float64}
end

"""Thermodynamic database snapshot. The cache may share it across callers. Treat its containers as read-only."""
struct Database
    name::String
    source_file::String
    schema_version::String
    pitzer_mode::Bool
    species::Dict{String,SpeciesRecord}
    master_species::Dict{String,Vector{String}}
    phases::Dict{String,PhaseRecord}
    redox_parents::Dict{String,String}
    pitzer_params::Vector{PitzerParamRecord}
    named_expressions::Dict{String,String}
    llnl_mode::Bool
    llnl::Union{Nothing,LLNLActivityParameters}
end

function Database(name, source, schema, pitzer_mode, species, masters, phases, parents, params, expressions)
    return Database(name, source, schema, pitzer_mode, species, masters, phases, parents,
                    params, expressions, false, nothing)
end

const _BUILTIN_DATABASES = (:phreeqc, :pitzer, :wateq4f, :llnl)
const _DATABASE_LOCK = ReentrantLock()
const _DATABASE_CACHE = Dict{Tuple{String,Float64},Database}()

_redox_key(key) = match(r"^([A-Z][a-z]?)\(([+-]?[0-9]+)\)$", key)

function _canonical_element(key)
    label = strip(key)
    m = _redox_key(label)
    m === nothing && return String(label)
    element, state = m.captures
    sign = first(state) in ('+', '-') || state == "0" ? "" : "+"
    return element * "(" * sign * state * ")"
end

function _element_parent(key)
    m = _redox_key(key)
    return m === nothing ? String(key) : String(m.captures[1])
end

_float_vector(values) = Float64[x for x in values]
_amounts(object) = Dict{String,Float64}(String(k) => Float64(v) for (k, v) in pairs(object))
_coefficients(record, field) = _float_vector(get(get(record, field, (;)), :coeffs, ()))

function _enthalpy_in_kj(value, units, name)
    unit = replace(lowercase(strip(units)), "/mol" => "")
    unit == "kj" && return value
    unit == "j" && return value / 1000
    unit == "kcal" && return value * 4.184
    unit == "cal" && return value * 0.004184
    throw(ArgumentError("unknown enthalpy unit $(units) in record $name"))
end

function _enthalpy(record)
    h = get(record, :delta_h, nothing)
    h === nothing && return 0.0
    return _enthalpy_in_kj(Float64(h.value), String(h.unit), record.name)
end

function _species_kinds(records)
    kinds = Dict("H2O" => :solvent, "e-" => :electron, "X-" => :exchange)
    for record in records
        name = String(record.name)
        # The distributed databases store exchange and surface sites as ordinary species records.
        startswith(name, "Hfo_") && (kinds[name] = :surface)
    end
    changed = true
    while changed
        changed = false
        for record in records
            name = String(record.name)
            haskey(kinds, name) && continue
            sites = Set{Symbol}()
            for side in (record.reaction, record.products)
                for (token, amount) in pairs(side)
                    iszero(amount) && continue
                    kind = get(kinds, String(token), :aqueous)
                    kind in (:exchange, :surface) && push!(sites, kind)
                end
            end
            isempty(sites) && continue
            length(sites) == 1 || throw(ArgumentError("species $name references both exchange and surface sites"))
            kinds[name] = only(sites)
            changed = true
        end
    end
    return kinds
end

function _species_record(record, kind, is_master)
    activity = get(record, :activity, (;))
    volume = get(record, :Vm, (;))
    terms = NamedLogKTerm[NamedLogKTerm(String(term.name), Float64(term.coef))
                          for term in get(record, :add_logk, ())]
    # Schema 0.2 represents explicit DH parameters with the model and a/b values; there is no separate gflag.
    charge = Float64(record.charge)
    gflag = if kind in (:solvent, :electron)
        3
    elseif iszero(charge)
        0
    elseif get(activity, :model, "") == "debye_huckel"
        2
    else
        1
    end
    llnl_gflag = get(record, :co2_llnl_gamma, false) ? 0x08 : haskey(record, :llnl_gamma) ? 0x07 : 0x00
    # PHREEQC uses a salting-out coefficient of 0.1 for neutral aqueous species without an explicit -gamma.
    default_b = kind === :aqueous && iszero(charge) ? 0.1 : 0.0
    return SpeciesRecord(
        String(record.name), kind, charge,
        Float64(get(record, :llnl_gamma, get(activity, :a, 0.0))), Float64(get(activity, :b, default_b)), gflag,
        Float64(get(record, :log_k_25C, 0.0)), _enthalpy(record), _coefficients(record, :analytic),
        _amounts(record.reaction), _amounts(record.products),
        _amounts(get(record, :mole_balance, (;))),
        _coefficients(record, :Vm), String(get(volume, :units, "")), terms, is_master, llnl_gflag,
    )
end

function _phase_record(record)
    name = String(record.name)
    formula = get(record, :formula, nothing)
    formula isa AbstractString && !isempty(strip(formula)) ||
        throw(ArgumentError("phase $name requires a nonempty formula"))
    stoich = get(record, :aqueous_stoich, nothing)
    stoich isa AbstractDict || throw(ArgumentError("phase $name requires an aqueous_stoich object"))
    eos = get(record, :pr_eos, (;))
    volume = _coefficients(record, :Vm)
    return PhaseRecord(
        name, String(formula), Float64(get(record, :log_k_25C, 0.0)), _enthalpy(record),
        _coefficients(record, :analytic), _amounts(stoich), Float64(get(eos, :T_c, 0.0)),
        Float64(get(eos, :P_c, 0.0)), Float64(get(eos, :Omega, 0.0)), isempty(volume) ? 0.0 : first(volume),
    )
end

function _master_species_name(name, species_names)
    name in species_names && return name
    # Some master-species tables use Cu+1, while species records use the equivalent shorthand Cu+.
    alias = if occursin(r"[+-]1$", name)
        chop(name)
    elseif !isempty(name) && last(name) in ('+', '-')
        name * "1"
    else
        name
    end
    return alias in species_names ? alias : name
end

function _llnl_activity_parameters(raw)
    table = get(raw, :llnl, (;))
    isempty(table) && return nothing
    nodes = _float_vector(table.temperatures)
    a, b, bdot = _float_vector(table.dh_a), _float_vector(table.dh_b), _float_vector(table.bdot)
    co2 = _float_vector(table.co2_coefs)
    length(nodes) >= 2 && all(>(0), diff(nodes)) &&
        all(v -> length(v) == length(nodes) && all(isfinite, v), (a, b, bdot)) &&
        all(isfinite, nodes) && length(co2) == 5 && all(isfinite, co2) ||
        throw(ArgumentError("invalid LLNL activity temperature table or CO₂ coefficients"))
    return LLNLActivityParameters(nodes, a, b, bdot, Tuple(co2))
end

function _read_database(path)
    raw = open(JSON3.read, path)
    version = get(raw, :schema_version, nothing)
    version == "0.2" || throw(ArgumentError("database $path has unsupported schema_version $(repr(version))"))
    phases = Dict{String,PhaseRecord}()
    for raw_phase in raw.phases
        phase = _phase_record(raw_phase)
        haskey(phases, phase.name) && throw(ArgumentError("duplicate phase $(phase.name)"))
        phases[phase.name] = phase
    end

    masters = Dict{String,Vector{String}}()
    parents = Dict{String,String}()
    master_names = Set{String}()
    species_names = Set(String(row.name) for row in raw.species)
    for row in raw.master_species
        label = String(row.element)
        master = _master_species_name(String(row.master_species), species_names)
        names = get!(Vector{String}, masters, label)
        master in names || push!(names, master)
        push!(master_names, master)
        parent = _element_parent(label)
        if parent != label
            parents[label] = parent
            parents[_canonical_element(label)] = parent
        end
    end
    kinds = _species_kinds(raw.species)
    species = Dict{String,SpeciesRecord}()
    for row in raw.species
        name = String(row.name)
        haskey(species, name) && throw(ArgumentError("duplicate species $name"))
        species[name] = _species_record(row, get(kinds, name, :aqueous), name in master_names)
    end
    params = PitzerParamRecord[PitzerParamRecord(String(row.type), String.(collect(row.species)), _float_vector(row.a))
                               for row in get(raw, :pitzer_params, ())]
    expressions = Dict{String,String}(String(k) => String(v) for (k, v) in pairs(get(raw, :named_expressions, (;))))
    name = String(raw.name)
    pitzer_mode = name == "pitzer" || !isempty(params)
    llnl = _llnl_activity_parameters(raw)
    (name == "llnl" || any(sp -> !iszero(sp.llnl_gflag), values(species))) && llnl === nothing &&
        throw(ArgumentError("database $name lacks LLNL activity parameters"))
    return Database(name, String(raw.source_file), String(version), pitzer_mode,
                    species, masters, phases, parents, params, expressions, llnl !== nothing, llnl)
end

"""
    load_database(name_or_path; cache=true)

Load a bundled database by symbol or read a custom schema 0.2 file. The cache is keyed by
normalized absolute path and modification time. Disable caching to obtain an independent copy.
"""
function load_database(name_or_path::Union{Symbol,AbstractString}; cache::Bool=true)
    path = if name_or_path isa Symbol
        name_or_path in _BUILTIN_DATABASES || throw(ArgumentError("unknown database symbol $name_or_path"))
        joinpath(@__DIR__, "..", "database", string(name_or_path) * ".json")
    else
        name_or_path
    end
    path = normpath(abspath(path))
    isfile(path) || throw(ArgumentError("database file not found: $path"))
    cache || return _read_database(path)
    return lock(_DATABASE_LOCK) do
        modified = mtime(path)
        key = (path, modified)
        haskey(_DATABASE_CACHE, key) && return _DATABASE_CACHE[key]
        database = _read_database(path)
        mtime(path) == modified || throw(ArgumentError("database file changed during loading: $path"))
        for old_key in collect(keys(_DATABASE_CACHE))
            first(old_key) == path && delete!(_DATABASE_CACHE, old_key)
        end
        _DATABASE_CACHE[key] = database
        return database
    end
end
