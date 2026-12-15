const _ELEMENT_SYMBOLS = Set(split("""
H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn
Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La
Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi
Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt
Ds Rg Cn Nh Fl Mc Lv Ts Og
"""))

function _add_amounts!(destination, source, factor)
    for (key, amount) in source
        destination[key] = get(destination, key, 0.0) + factor * amount
    end
    return destination
end

_formula_digit(c) = '0' <= c <= '9'

function _formula_number(chars, i, invalid)
    i > length(chars) && return (1.0, i)
    start = i
    while i <= length(chars) && _formula_digit(chars[i])
        i += 1
    end
    if i < length(chars) && chars[i] == '.' && _formula_digit(chars[i + 1])
        i += 1
        while i <= length(chars) && _formula_digit(chars[i])
            i += 1
        end
    end
    i == start && return (1.0, i)
    number = parse(Float64, String(chars[start:i-1]))
    isfinite(number) && number > 0 || invalid("coefficient must be finite and positive")
    return (number, i)
end

function _formula_group(chars, i, closing, invalid, oxidation_keys)
    atoms = Dict{String,Float64}()
    while i <= length(chars)
        ch = chars[i]
        if ch == closing
            isempty(atoms) && invalid("empty group")
            return (atoms, i + 1)
        elseif ch in (':', '·') && closing === nothing
            break
        elseif ch in ('(', '[')
            inner, i = _formula_group(chars, i + 1, ch == '(' ? ')' : ']', invalid, oxidation_keys)
            factor, i = _formula_number(chars, i, invalid)
            _add_amounts!(atoms, inner, factor)
        elseif 'A' <= ch <= 'Z'
            start = i
            i += 1
            if i <= length(chars) && 'a' <= chars[i] <= 'z'
                i += 1
            end
            symbol = String(chars[start:i-1])
            symbol in _ELEMENT_SYMBOLS || invalid("unknown element symbol $symbol")
            key = symbol
            if oxidation_keys && i <= length(chars) && chars[i] == '('
                tag = match(r"^\(([+-]?[0-9]+)\)", String(chars[i:end]))
                if tag !== nothing
                    key = _canonical_element(symbol * tag.match)
                    i += length(tag.match)
                end
            end
            factor, i = _formula_number(chars, i, invalid)
            atoms[key] = get(atoms, key, 0.0) + factor
        else
            invalid("unexpected character $ch at position $i")
        end
    end
    closing === nothing || invalid("missing closing delimiter $closing")
    isempty(atoms) && invalid("empty hydrate segment or missing element")
    return (atoms, i)
end

function _parse_formula(formula, context, oxidation_keys)
    location = isempty(context) ? "" : " ($context)"
    invalid(reason) = throw(ArgumentError("invalid chemical formula $(repr(formula))$location: $reason"))
    chars = collect(formula)
    atoms = Dict{String,Float64}()
    i = 1
    while true
        factor, i = _formula_number(chars, i, invalid)
        segment, i = _formula_group(chars, i, nothing, invalid, oxidation_keys)
        _add_amounts!(atoms, segment, factor)
        i > length(chars) && break
        i += 1
    end
    all(isfinite, values(atoms)) || invalid("atomic stoichiometry exceeds the finite range")
    return atoms
end

"""
    parse_formula_strict(formula; context="")

Parse standard element symbols, parentheses, fractional subscripts, and hydrate groups separated by a colon or middle dot. Invalid input raises a contextual error.
"""
parse_formula_strict(formula::AbstractString; context::AbstractString="") =
    _parse_formula(formula, context, false)

"""Strip the trailing charge from an aqueous species name and parse its elemental composition. Electrons contain no atoms."""
function parse_species_composition(sp::SpeciesRecord)
    sp.name == "e-" && return Dict{String,Float64}()
    formula = replace(sp.name, r"(?:[+-][0-9]+|[+-]+)$" => "")
    return parse_formula_strict(formula; context="aqueous species $(sp.name)")
end

"""Pitzer parameters indexed by active species."""
struct CompiledPitzerParam
    typ::String
    species::Vector{Int}
    coeffs::Vector{Float64}
    kind::Symbol
    alpha::Float64
end

"""Compiled temperature-dependent equilibrium constant parameters."""
struct LogKExpression
    logk_25C::Float64
    delta_h::Float64
    analytic::Vector{Float64}
end

"""Compiled named logK expressions and their weights."""
struct CompiledLogKTerm
    coefficient::Float64
    expression::LogKExpression
end

"""Static chemical system produced by compilation. Treat its arrays and lookup tables as read-only."""
struct CompiledSystem
    database_name::String
    total_species::Int
    redox_mode::Symbol
    elements::Vector{String}
    element_pools::Dict{String,String}
    species_names::Vector{String}
    phase_names::Vector{String}
    species_indices::Dict{String,Int}
    phase_lookup::Dict{String,Int}
    dep_offsets::Vector{Int}
    dep_indices::Vector{Int}
    dep_coeffs::Vector{Float64}
    self_stoich::Vector{Float64}
    elem_matrix::Matrix{Float64}
    species_h::Vector{Float64}
    species_o::Vector{Float64}
    species_q::Vector{Float64}
    species_charge::Vector{Float64}
    master_dep::Matrix{Float64}
    phase_elem::Matrix{Float64}
    phase_h::Vector{Float64}
    phase_o::Vector{Float64}
    phase_q::Vector{Float64}
    phase_offsets::Vector{Int}
    phase_indices::Vector{Int}
    phase_coeffs::Vector{Float64}
    pitzer_params::Vector{CompiledPitzerParam}
    logk_25C::Vector{Float64}
    delta_h::Vector{Float64}
    analytic_coeffs::Vector{Vector{Float64}}
    dha::Vector{Float64}
    dhb::Vector{Float64}
    gflag::Vector{Int}
    vm::Vector{Vector{Float64}}
    vm_units::Vector{String}
    add_logk::Vector{Vector{NamedLogKTerm}}
    phase_logk::Vector{LogKExpression}
    phase_vm::Vector{Float64}
    named_logk::Vector{Vector{CompiledLogKTerm}}
    solutes::Vector{Int}
    pitzer_mode::Bool
    llnl_mode::Bool
    llnl_gflags::Vector{UInt8}
    etheta_pairs::Vector{NTuple{2,Int}}
    chloride_index::Int
    macinnes_virtual_params::Vector{CompiledPitzerParam}
    macinnes_virtual_etheta::Vector{NTuple{2,Int}}
    macinnes::Union{Nothing,NTuple{3,NTuple{6,Float64}}}
    phase_pr::Vector{NTuple{3,Float64}}
    gas_phases::Vector{Bool}
    database::Database
end

"""Number of active species, including basis species and the solvent."""
nspecies(sys::CompiledSystem) = length(sys.species_names)
"""Number of declared phases."""
nphases(sys::CompiledSystem) = length(sys.phase_names)
"""Number of independent conservation pools excluding H and O."""
nelements(sys::CompiledSystem) = length(sys.elements)
"""Return the one-based active species index, or `nothing` if absent."""
species_index(sys::CompiledSystem, name::AbstractString) = get(sys.species_indices, name, nothing)
"""Return the one-based phase index, or `nothing` if absent."""
phase_index(sys::CompiledSystem, name::AbstractString) = get(sys.phase_lookup, name, nothing)

function Base.show(io::IO, sys::CompiledSystem)
    ratio = 100 * nspecies(sys) / max(sys.total_species, 1)
    print(io, "CompiledSystem(", sys.database_name, ", ", nelements(sys), " element pools, ",
          nspecies(sys), "/", sys.total_species, " species (", round(ratio; digits=1),
          "%), phases=", sys.phase_names, ", redox=", sys.redox_mode, ")")
end

function _master_tables(db)
    masters = Dict{String,Vector{String}}()
    valences = Dict{String,Vector{String}}()
    for (label, names) in db.master_species
        key = _canonical_element(label)
        target = get!(Vector{String}, masters, key)
        union!(target, names)
        parent = _element_parent(key)
        if parent != key
            states = get!(Vector{String}, valences, parent)
            key in states || push!(states, key)
        end
    end
    return masters, valences
end

function _phase_pool(db, parent, phases, compositions, masters, valences, mode)
    states = get(valences, parent, String[])
    isempty(states) && return parent
    mode === :free && return parent
    length(states) == 1 && return only(states)

    # Trace the phase reaction back to oxidation-state master species, for example CO2(g) → CO2 → CO3-2.
    # An electron-transfer path cannot establish an oxidation state. If multiple states remain, the caller must select a pool explicitly.
    pending = String[]
    for (phase, atoms) in zip(phases, compositions)
        haskey(atoms, parent) || continue
        for (name, amount) in phase.aqueous_stoich
            !iszero(amount) && push!(pending, name)
        end
    end
    seen = Set{String}()
    possibilities = Set{String}()
    while !isempty(pending)
        name = pop!(pending)
        name in seen && continue
        push!(seen, name)
        known = filter(state -> name in masters[state], states)
        if !isempty(known)
            union!(possibilities, known)
            continue
        end
        sp = get(db.species, name, nothing)
        sp === nothing && continue
        sides = (sp.reaction_reactants, sp.reaction_products)
        any(side -> !iszero(get(side, "e-", 0.0)), sides) && continue
        for side in sides, (token, amount) in side
            !iszero(amount) && token ∉ seen && push!(pending, token)
        end
    end
    length(possibilities) == 1 && return only(possibilities)
    throw(ArgumentError("phase introduces element $(parent) with an ambiguous oxidation-state pool. Specify elements explicitly"))
end

function _basis(db, elements, phases, compositions, mode, excluded)
    masters, valences = _master_tables(db)
    labels = Dict{String,String}()
    pools = String[]
    for input in elements
        key = _canonical_element(input)
        parent = _element_parent(key)
        parent in ("H", "O") && continue
        haskey(masters, key) || throw(ArgumentError("unknown master element $input"))
        if mode === :nonredox && key == parent && length(get(valences, parent, String[])) > 1
            throw(ArgumentError("nonredox mode requires an explicit oxidation state for $parent"))
        end
        pool = mode === :free ? parent : key
        labels[String(input)] = labels[key] = pool
        pool in pools || push!(pools, pool)
    end
    phase_elements = Set{String}(key for atoms in compositions for key in keys(atoms) if key ∉ ("H", "O"))
    for parent in sort!(collect(phase_elements))
        any(pool -> _element_parent(pool) == parent, pools) && continue
        key = _phase_pool(db, parent, phases, compositions, masters, valences, mode)
        labels[parent] = key
        push!(pools, key)
    end

    names = mode === :nonredox ? ["H2O", "H+"] : ["H2O", "H+", "e-"]
    for pool in pools
        parent = _element_parent(pool)
        if parent == pool && count(k -> _element_parent(k) == parent, pools) > 1
            throw(ArgumentError("parent element pool $pool overlaps an explicit oxidation-state pool"))
        end
        candidates = get(masters, pool, String[])
        length(candidates) == 1 || throw(ArgumentError("element pool $pool has no unique master species"))
        name = only(candidates)
        name in names && throw(ArgumentError("element pool $pool has master species $name already in the basis"))
        push!(names, name)
    end
    for name in names
        haskey(db.species, name) || throw(ArgumentError("missing basis species $name"))
        name in excluded && throw(ArgumentError("cannot exclude basis species $name"))
        db.species[name].kind in (:solvent, :electron, :aqueous) ||
            throw(ArgumentError("nonaqueous species $name cannot serve as a basis species"))
    end
    blocked_valences = Set{String}()
    if mode !== :free
        # Explicit independent oxidation-state pools reject shortcuts through undeclared master species in other pools.
        for pool in pools
            parent = _element_parent(pool)
            mode === :fixed && pool == parent && continue
            for state in get(valences, parent, String[])
                for name in masters[state]
                    name in names || push!(blocked_valences, name)
                end
            end
        end
    end
    return pools, labels, names, blocked_valences
end

function _reaction_dependencies(db, basis, excluded, blocked_valences, mode)
    base = Set(basis)
    deps = Dict{String,Vector{String}}()
    for (name, sp) in db.species
        sp.kind === :aqueous && name ∉ base && name ∉ excluded && name ∉ blocked_valences || continue
        tokens = Set{String}(token for side in (sp.reaction_reactants, sp.reaction_products)
                             for (token, amount) in side if token != name && !iszero(amount))
        if mode === :nonredox && "e-" in tokens
            continue
        end
        # Identity reactions without other participants declare a species but cannot produce it.
        if isempty(tokens) && get(sp.reaction_products, name, 0.0) == get(sp.reaction_reactants, name, 0.0)
            continue
        end
        deps[name] = sort!(collect(tokens))
    end

    # Recursively remove nodes with missing edges before applying Kahn's forward reachability pass.
    # This distinguishes closed dependency cycles from ordinary unreachable nodes.
    while true
        missing = String[name for (name, tokens) in deps
                         if any(token -> token ∉ base && !haskey(deps, token), tokens)]
        isempty(missing) && return deps
        for name in missing
            delete!(deps, name)
        end
    end
end

function _topological_species(deps, basis)
    children = Dict{String,Vector{String}}()
    indegree = Dict{String,Int}()
    base = Set(basis)
    order = copy(basis)
    for name in sort!(collect(keys(deps)))
        degree = 0
        for parent in deps[name]
            if parent ∉ base
                push!(get!(Vector{String}, children, parent), name)
                degree += 1
            end
        end
        indegree[name] = degree
        iszero(degree) && push!(order, name)
    end
    head = length(basis) + 1
    while head <= length(order)
        for child in get(children, order[head], ())
            indegree[child] -= 1
            iszero(indegree[child]) && push!(order, child)
        end
        head += 1
    end
    if length(order) != length(basis) + length(deps)
        blocked = sort!([name for (name, degree) in indegree if degree > 0])
        throw(ArgumentError("cyclic dependency in aqueous reactions involving $(join(blocked, ", "))"))
    end
    return order
end

function _compile_dependencies(records, indices, deps, nbasis)
    offsets = Int[1]
    dep_indices = Int[]
    coefficients = Float64[]
    self = ones(length(records))
    master = zeros(length(records), nbasis)
    for (i, sp) in enumerate(records)
        if i <= nbasis
            master[i, i] = 1.0
        else
            products, reactants = sp.reaction_products, sp.reaction_reactants
            net(name) = get(products, name, 0.0) - get(reactants, name, 0.0)
            alpha = net(sp.name)
            isfinite(alpha) && !iszero(alpha) || throw(ArgumentError("reaction for species $(sp.name) lacks a valid coefficient for that species"))
            self[i] = alpha
            for name in deps[sp.name]
                coefficient = -net(name) / alpha
                iszero(coefficient) && continue
                parent = indices[name]
                push!(dep_indices, parent)
                push!(coefficients, coefficient)
                for j in 1:nbasis
                    master[i, j] += coefficient * master[parent, j]
                end
            end
        end
        push!(offsets, length(dep_indices) + 1)
    end
    return offsets, dep_indices, coefficients, self, master
end

function _inventory_atoms(sp, physical)
    isempty(sp.mole_balance) && return physical
    inventory = Dict{String,Float64}()
    for (formula, factor) in sp.mole_balance
        atoms = _parse_formula(formula, "mole_balance for species $(sp.name)", true)
        _add_amounts!(inventory, atoms, factor)
    end
    return inventory
end

function _element_inventory(records, physical, pools, master, nspecial, mode)
    rows = Dict{String,Vector{Int}}()
    for (row, pool) in enumerate(pools)
        push!(get!(Vector{Int}, rows, _element_parent(pool)), row)
    end
    matrix = zeros(length(pools), length(records))
    basis_end = size(master, 2)
    for (i, sp) in enumerate(records)
        atoms = _inventory_atoms(sp, physical[i])
        for (key, amount) in atoms
            parent = _element_parent(key)
            parent in ("H", "O") && continue
            group = get(rows, parent, Int[])
            isempty(group) && throw(ArgumentError("species $(sp.name) contains undeclared element $key"))
            if mode === :nonredox && key != parent && all(row -> pools[row] ∉ (key, parent), group)
                throw(ArgumentError("in nonredox mode, mole_balance for species $(sp.name) references undeclared oxidation state $key"))
            end
            if i <= basis_end
                row = i - nspecial
                row in group || throw(ArgumentError("basis species $(sp.name) does not correspond to element pool $key"))
                matrix[row, i] += amount
            elseif length(group) == 1
                matrix[only(group), i] += amount
            elseif key != parent
                row_at = findfirst(row -> pools[row] == key, group)
                row_at === nothing && throw(ArgumentError("mole_balance for species $(sp.name) references undeclared oxidation state $key"))
                matrix[group[row_at], i] += amount
            else
                contributions = [master[i, row + nspecial] * matrix[row, row + nspecial] for row in group]
                isapprox(sum(contributions), amount; atol=1e-10, rtol=1e-10) ||
                    throw(ArgumentError("cannot assign $key in species $(sp.name) to an independent oxidation-state pool"))
                matrix[group, i] .+= contributions
            end
        end
    end
    # Each independent pool has its own unique chemical basis column, so the diagonal entries establish full row rank.
    for row in eachindex(pools)
        matrix[row, row + nspecial] > 0 ||
            throw(ArgumentError("master species lacks a positive stoichiometric coefficient for element pool $(pools[row])"))
    end
    return matrix
end

function _compile_phases(phases, compositions, indices, physical, elem_matrix, pools)
    offsets = Int[1]
    slots = Int[]
    coefficients = Float64[]
    phase_elem = zeros(length(pools), length(phases))
    for (j, (phase, atoms)) in enumerate(zip(phases, compositions))
        balance = Dict{String,Float64}()
        for (name, amount) in sort!(collect(phase.aqueous_stoich); by=first)
            iszero(amount) && continue
            i = get(indices, name, nothing)
            i === nothing && throw(ArgumentError("phase $(phase.name) references inactive aqueous species $name"))
            push!(slots, i)
            push!(coefficients, amount)
            _add_amounts!(balance, physical[i], amount)
            for k in axes(phase_elem, 1)
                phase_elem[k, j] += amount * elem_matrix[k, i]
            end
        end
        for key in union(keys(atoms), keys(balance))
            target, actual = get(atoms, key, 0.0), get(balance, key, 0.0)
            isapprox(target, actual; atol=1e-9, rtol=1e-9) ||
                throw(ArgumentError("phase $(phase.name) has inconsistent stoichiometry for $key between its formula and aqueous reaction ($target vs $actual)"))
        end
        # For single-pool elements, retain the exact value from the formula. Allocate elements split across pools by reaction projection.
        for (row, pool) in enumerate(pools)
            parent = _element_parent(pool)
            group = findall(key -> _element_parent(key) == parent, pools)
            target = get(atoms, parent, 0.0)
            if length(group) == 1
                phase_elem[row, j] = target
            else
                isapprox(target, sum(view(phase_elem, group, j)); atol=1e-9, rtol=1e-9) ||
                    throw(ArgumentError("inconsistent stoichiometry for $parent oxidation-state pools in phase $(phase.name)"))
            end
        end
        push!(offsets, length(slots) + 1)
    end
    return phase_elem, offsets, slots, coefficients
end

function _pitzer_alpha(kind, z1, z2)
    if kind === :b1
        return abs(z1) == abs(z2) == 2 ? 1.4 : 2.0
    elseif kind === :b2
        return abs(z1) == 1 || abs(z2) == 1 || abs(z1) == abs(z2) == 2 ? 12.0 : 50.0
    end
    return 0.0
end

function _compile_pitzer(db, indices, charges, solutes)
    params = CompiledPitzerParam[]
    etheta = NTuple{2,Int}[]
    virtual_params = CompiledPitzerParam[]
    virtual_etheta = NTuple{2,Int}[]
    db.pitzer_mode || return params, etheta, 0, virtual_params, virtual_etheta, nothing
    alphas = Dict{NTuple{2,String},Vector{Float64}}()
    reference = Dict{Symbol,Vector{Float64}}()
    for parameter in db.pitzer_params
        kind = Symbol(lowercase(parameter.typ))
        if length(parameter.species) != 2
            continue
        end
        a, b = parameter.species
        key = a <= b ? (a, b) : (b, a)
        if kind === :alphas
            alphas[key] = parameter.coeffs
        elseif key == ("Cl-", "K+") && kind in (:b0, :b1, :c0)
            reference[kind] = parameter.coeffs
        end
    end
    macinnes = isempty(reference) ? nothing : ntuple(3) do i
        coeffs = get(reference, (:b0, :b1, :c0)[i], ())
        ntuple(j -> j <= length(coeffs) ? coeffs[j] : 0.0, 6)
    end
    cl = get(indices, "Cl-", 0)
    # The reference chloride participates at zero molality when absent from
    # the compiled aqueous species. The extra index is only in Pitzer scratch.
    virtual_cl = iszero(cl) && macinnes !== nothing
    reference_cl = virtual_cl ? length(charges) + 1 : cl
    pitzer_index(name) = name == "Cl-" ? reference_cl : get(indices, name, 0)
    charge(i) = i == reference_cl && virtual_cl ? -1.0 : charges[i]
    for parameter in db.pitzer_params
        kind = Symbol(lowercase(parameter.typ))
        kind === :alphas && continue
        all(name -> !iszero(pitzer_index(name)), parameter.species) || continue
        kind === :lamda && (kind = :lambda)
        binary = kind in (:b0, :b1, :b2, :c0, :theta, :lambda)
        ternary = kind in (:psi, :zeta)
        (binary || ternary) && length(parameter.species) == (binary ? 2 : 3) ||
            throw(ArgumentError("unsupported Pitzer parameter type $(parameter.typ) or species count"))
        ids = pitzer_index.(parameter.species)
        all(i -> (virtual_cl && i == reference_cl) || i in solutes, ids) ||
            throw(ArgumentError("Pitzer parameters cannot reference the solvent or electrons"))
        z1, z2 = charge(ids[1]), charge(ids[2])
        kind === :c0 && iszero(z1 * z2) && throw(ArgumentError("Pitzer C0 requires two charged species"))
        alpha = _pitzer_alpha(kind, z1, z2)
        if kind in (:b1, :b2)
            a, b = parameter.species
            key = a <= b ? (a, b) : (b, a)
            custom = get(alphas, key, nothing)
            which = kind === :b1 ? 1 : 2
            if custom !== nothing && length(custom) >= which
                alpha = custom[which]
            end
        end
        target = virtual_cl && reference_cl in ids ? virtual_params : params
        push!(target, CompiledPitzerParam(parameter.typ, ids, copy(parameter.coeffs), kind, alpha))
    end
    for i in eachindex(solutes), j in (i+1):length(solutes)
        a, b = solutes[i], solutes[j]
        if charges[a] * charges[b] > 0 && charges[a] != charges[b]
            push!(etheta, (a, b))
        end
    end
    if virtual_cl
        for i in solutes
            charges[i] < 0 && charges[i] != -1 && push!(virtual_etheta, (i, reference_cl))
        end
    end
    return params, etheta, cl, virtual_params, virtual_etheta, macinnes
end

function _compile_named_logk(records, definitions)
    parsed = Dict{String,LogKExpression}()
    return map(records) do record
        terms = CompiledLogKTerm[]
        for term in record.add_logk
            expression = get!(parsed, term.name) do
                body = get(definitions, term.name, nothing)
                body === nothing && throw(ArgumentError("missing named equilibrium constant $(term.name)"))
                _parse_named_logk(term.name, body)
            end
            push!(terms, CompiledLogKTerm(term.coefficient, expression))
        end
        terms
    end
end

_atom_vector(compositions, atom) = [get(atoms, atom, 0.0) for atoms in compositions]

"""
    compile_system(db; elements, phases=[], redox_mode=:fixed, exclude_species=[])

Compile the aqueous DAG, phase references, conservation stoichiometry, and Pitzer subtables from the master species. Temperature, pressure, and composition are evaluated separately.
"""
function compile_system(db::Database;
                        elements::AbstractVector{<:AbstractString},
                        phases::AbstractVector{<:AbstractString}=String[],
                        redox_mode::Symbol=:fixed,
                        exclude_species::AbstractVector{<:AbstractString}=String[])
    redox_mode in (:fixed, :free, :nonredox) || throw(ArgumentError("unknown redox mode $redox_mode"))
    phase_names = unique(String.(phases))
    phase_records = PhaseRecord[]
    for name in phase_names
        haskey(db.phases, name) || throw(ArgumentError("undefined phase $name"))
        phase = db.phases[name]
        if redox_mode === :nonredox && !iszero(get(phase.aqueous_stoich, "e-", 0.0))
            throw(ArgumentError("phase $name depends on e- in nonredox mode"))
        end
        push!(phase_records, phase)
    end
    phase_atoms = [parse_formula_strict(phase.formula; context="phase $(phase.name)") for phase in phase_records]
    excluded = Set(exclude_species)
    pools, aliases, basis, blocked = _basis(db, elements, phase_records, phase_atoms, redox_mode, excluded)
    deps = _reaction_dependencies(db, basis, excluded, blocked, redox_mode)
    species_names = _topological_species(deps, basis)
    indices = Dict(name => i for (i, name) in enumerate(species_names))
    records = [db.species[name] for name in species_names]
    atoms = parse_species_composition.(records)
    offsets, slots, coeffs, self, master = _compile_dependencies(records, indices, deps, length(basis))
    elem_matrix = _element_inventory(records, atoms, pools, master,
                                     length(basis) - length(pools), redox_mode)
    phase_elem, phase_offsets, phase_slots, phase_coeffs =
        _compile_phases(phase_records, phase_atoms, indices, atoms, elem_matrix, pools)
    h, o = _atom_vector(atoms, "H"), _atom_vector(atoms, "O")
    ph, po = _atom_vector(phase_atoms, "H"), _atom_vector(phase_atoms, "O")
    solutes = findall(sp -> sp.kind === :aqueous, records)
    charges = [sp.charge for sp in records]
    params, etheta, cl, virtual_params, virtual_etheta, macinnes = _compile_pitzer(db, indices, charges, solutes)
    phase_logk = [LogKExpression(phase.logk_25C, phase.delta_h, copy(phase.analytic_coeffs))
                  for phase in phase_records]
    return CompiledSystem(
        db.name, length(db.species), redox_mode, pools, aliases, species_names, phase_names,
        indices, Dict(name => i for (i, name) in enumerate(phase_names)),
        offsets, slots, coeffs, self, elem_matrix, h, o, h .- 2 .* o, charges, master,
        phase_elem, ph, po, ph .- 2 .* po, phase_offsets, phase_slots, phase_coeffs,
        params, [sp.logk_25C for sp in records], [sp.delta_h for sp in records],
        [copy(sp.analytic_coeffs) for sp in records], [sp.dha for sp in records], [sp.dhb for sp in records],
        [sp.gflag for sp in records], [copy(sp.vm) for sp in records], [sp.vm_units for sp in records],
        [copy(sp.add_logk) for sp in records],
        phase_logk, [phase.vm for phase in phase_records], _compile_named_logk(records, db.named_expressions),
        solutes, db.pitzer_mode, db.llnl_mode, [sp.llnl_gflag for sp in records],
        etheta, cl, virtual_params, virtual_etheta, macinnes,
        [(phase.t_c, phase.p_c, phase.omega) for phase in phase_records],
        [endswith(phase.name, "(g)") for phase in phase_records], db,
    )
end
