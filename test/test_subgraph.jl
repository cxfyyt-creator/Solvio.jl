@testset "Strict chemical formulas and aqueous composition" begin
    cases = (
        ("CaSO4:2H2O", Dict("Ca"=>1, "S"=>1, "O"=>6, "H"=>4)),
        ("CaSO4·2H2O", Dict("Ca"=>1, "S"=>1, "O"=>6, "H"=>4)),
        ("Al(OH)3", Dict("Al"=>1, "O"=>3, "H"=>3)),
        ("Al2Si2O5(OH)4", Dict("Al"=>2, "Si"=>2, "O"=>9, "H"=>4)),
        ("KAl3Si3O10(OH)2", Dict("K"=>1, "Al"=>3, "Si"=>3, "O"=>12, "H"=>2)),
        ("KAlSi3O8", Dict("K"=>1, "Al"=>1, "Si"=>3, "O"=>8)),
        ("2[Fe(OH)2]0.5", Dict("Fe"=>1, "O"=>2, "H"=>2)),
        ("Na0.5Cl0.5", Dict("Na"=>0.5, "Cl"=>0.5)),
        ("2H2O", Dict("H"=>4, "O"=>2)),
        ("OgTsNhMcLvFlCn", Dict(x=>1 for x in ("Og","Ts","Nh","Mc","Lv","Fl","Cn"))),
    )
    for (formula, expected) in cases
        @test parse_formula_strict(formula) == expected
    end
    for formula in ("", "Al(OH", "Al[OH)3", "CaSO4:", ":H2O", "CaSO4··H2O",
                    "CaSO4·", "Xx2O", "Na_Cl", "Na+Cl", "2", "()", "0H2O", "Na..5")
        @test_throws ArgumentError parse_formula_strict(formula)
    end
    db = load_database(:phreeqc)
    for (name, atoms) in (("SO4-2", Dict("S"=>1, "O"=>4)), ("Fe+3", Dict("Fe"=>1)),
                          ("CaHCO3+", Dict("Ca"=>1, "H"=>1, "C"=>1, "O"=>3)),
                          ("CO2", Dict("C"=>1, "O"=>2)), ("e-", Dict()))
        @test Solvio.parse_species_composition(db.species[name]) == atoms
    end
end

@testset "Real systems and static compilation" begin
    db = load_database(:phreeqc)
    gyp = compile_system(db; elements=["Ca", "S(6)"], phases=["Gypsum", "Anhydrite"])
    @test gyp.species_names[1:3] == ["H2O", "H+", "e-"]
    @test gyp.elements == ["Ca", "S(+6)"]
    @test nspecies(gyp) < 30 && nelements(gyp) == 2 && nphases(gyp) == 2
    @test length(gyp.dep_offsets) == nspecies(gyp) + 1
    @test all(gyp.dep_indices[k] < i for i in 1:nspecies(gyp)
              for k in gyp.dep_offsets[i]:gyp.dep_offsets[i+1]-1)
    @test (gyp.phase_h, gyp.phase_o, gyp.phase_q) == ([4., 0.], [6., 4.], [-8., -8.])
    @test phase_index(gyp, "Gypsum") == 1 && phase_index(gyp, "absent") === nothing
    @test occursin("Gypsum", sprint(show, gyp))
    @test compile_system(db; elements=String[], phases=["Gypsum"]).elements == ["Ca", "S(+6)"]

    gas = compile_system(db; elements=String[], phases=["CO2(g)"])
    @test gas.elements == ["C(+4)"]
    @test species_index(gas, "CO2") !== nothing

    ca = compile_system(db; elements=["Ca", "C"], phases=["Calcite", "CO2(g)"])
    oh = species_index(ca, "OH-")
    @test all(iszero, ca.elem_matrix[:, oh])
    @test (ca.species_h[oh], ca.species_o[oh], ca.species_q[oh]) == (1., 1., -1.)
    @test ca.species_q[1] == 0
    @test ca.master_dep[oh, 1:2] == [1., -1.]
    for (name, atoms, basis) in (
        ("CO3-2", [0., 1.], [0., 0., 0., 0., 1.]),
        ("HCO3-", [0., 1.], [0., 1., 0., 0., 1.]),
        ("CaHCO3+", [1., 1.], [0., 1., 0., 1., 1.]),
        ("CaCO3", [1., 1.], [0., 0., 0., 1., 1.]),
    )
        i = species_index(ca, name)
        @test ca.elem_matrix[:, i] == atoms
        @test ca.master_dep[i, :] == basis
    end
    @test species_index(ca, "CaX2") === nothing
    no_water = compile_system(db; elements=["Ca","C"], exclude_species=["OH-"])
    @test species_index(no_water, "OH-") === nothing

    clay = compile_system(db; elements=["K","Al","Si"],
                          phases=["Gibbsite","Kaolinite","K-mica","K-feldspar"])
    @test nphases(clay) == 4
    for (j, name) in enumerate(clay.phase_names)
        slots = clay.phase_offsets[j]:clay.phase_offsets[j+1]-1
        mapped = Dict(clay.species_names[clay.phase_indices[k]] => clay.phase_coeffs[k] for k in slots)
        @test mapped == db.phases[name].aqueous_stoich
    end
    @test clay.phase_elem == [0. 0. 1. 1.; 1. 2. 3. 1.; 0. 2. 3. 3.]

    pdb = load_database(:pitzer)
    salt = compile_system(pdb; elements=["Na","Cl"])
    @test nspecies(salt) == 6
    @test 0 < length(salt.pitzer_params) < length(pdb.pitzer_params)
    actual = [(p.typ, salt.species_names[p.species], p.coeffs) for p in salt.pitzer_params]
    expected = [(p.typ, p.species, p.coeffs) for p in pdb.pitzer_params
                if all(name -> species_index(salt, name) !== nothing, p.species)]
    @test actual == expected

    llnl = load_database(:llnl)
    large = compile_system(llnl; elements=["Ca","C","Na","Cl"], phases=["Calcite"])
    @test length(llnl.species) == 1378 && nspecies(large) < 70
    @test nphases(large) == 1 && isempty(large.pitzer_params)
end

@testset "Oxidation-state pools and polyatomic stoichiometry" begin
    db = load_database(:phreeqc)
    keys = ["Fe(2)", "Fe(+3)"]
    fixed = compile_system(db; elements=keys)
    @test fixed.elements == ["Fe(+2)", "Fe(+3)"]
    @test fixed.elem_matrix[:, [species_index(fixed, "Fe+2"), species_index(fixed, "Fe+3")]] == [1. 0.; 0. 1.]
    @test species_index(fixed, "e-") == 3

    free = compile_system(db; elements=keys, redox_mode=:free)
    @test free.elements == ["Fe"]
    @test free.element_pools["Fe(+2)"] == free.element_pools["Fe(+3)"] == "Fe"
    @test free.elem_matrix[1, species_index(free, "Fe+3")] == 1

    nr = compile_system(db; elements=keys, redox_mode=:nonredox)
    @test nr.elements == fixed.elements
    @test species_index(nr, "e-") === nothing && species_index(nr, "H2") === nothing
    @test nr.elem_matrix[:, species_index(nr,"Fe+3")] == [0., 1.]
    ferrous = compile_system(db; elements=["Fe(2)"], redox_mode=:nonredox)
    @test species_index(ferrous,"Fe+3") === nothing
    @test_throws ArgumentError compile_system(db; elements=["Fe"], redox_mode=:nonredox)
    @test_throws ArgumentError compile_system(db; elements=["Fe(2)","S(-2)"], phases=["Pyrite"], redox_mode=:nonredox)
    @test_throws ArgumentError compile_system(db; elements=["Fe"], redox_mode=:unknown)
    @test_throws ArgumentError compile_system(db; elements=["Fe","Fe(2)"])

    nitrogen = compile_system(db; elements=["N(0)"])
    @test nitrogen.elem_matrix[1, species_index(nitrogen, "N2")] == 2
    sulfur = compile_system(load_database(:llnl); elements=["S"])
    @test sulfur.elem_matrix[1, species_index(sulfur, "S2O3-2")] == 2
    @test sulfur.elem_matrix[1, species_index(sulfur, "S2-2")] == 2
end

function fixture_species(name, reactants; products=Dict(name => 1.), balance=Dict{String,Float64}(), logk=0.)
    SpeciesRecord(name, name == "H2O" ? :solvent : name == "e-" ? :electron : :aqueous,
                  0., 0., 0., 0, logk, 0., Float64[], reactants, products,
                  balance, Float64[], "", Solvio.NamedLogKTerm[], false)
end

function fixture_db(extra; phases=Dict{String,PhaseRecord}(), masters=Dict("Ca" => ["Ca+2"]))
    records = [fixture_species(name, Dict(name => 1.)) for name in ("H2O", "H+", "e-", "Ca+2")]
    append!(records, extra)
    Database("fixture", "fixture.dat", "0.2", false, Dict(sp.name => sp for sp in records),
             masters, phases, Dict{String,String}(), PitzerParamRecord[], Dict{String,String}())
end

@testset "DAG input validation and expansion consistency" begin
    ferrous = fixture_species("Fe+2", Dict("Fe+2" => 1.))
    inconsistent = fixture_species("FeOH+", Dict("Fe+2" => 1., "H2O" => 1.);
                                   products=Dict("FeOH+" => 1., "H+" => 1.),
                                   balance=Dict("Fe(+3)" => 1.))
    redox = fixture_db([ferrous, inconsistent]; masters=Dict("Fe(+2)" => ["Fe+2"]))
    @test_throws r"nonredox.*Fe" compile_system(redox; elements=["Fe(2)"], redox_mode=:nonredox)

    ferric = fixture_species("Fe+3", Dict("Fe+3" => 1.))
    mixed = PhaseRecord("Mixed", "Fe2O", 0., 0., Float64[],
                        Dict("Fe+2"=>1., "Fe+3"=>1., "H2O"=>1., "H+"=>-2.), 0., 0., 0., 0.)
    ambiguous = fixture_db([ferrous, ferric]; phases=Dict("Mixed"=>mixed),
                           masters=Dict("Fe(+2)"=>["Fe+2"], "Fe(+3)"=>["Fe+3"]))
    @test_throws r"Fe.*ambiguous oxidation-state pool" compile_system(ambiguous; elements=String[], phases=["Mixed"])

    cycle = fixture_db([fixture_species("CaOH+", Dict("Ca(OH)2" => 1.)),
                        fixture_species("Ca(OH)2", Dict("CaOH+" => 1.))])
    @test_throws r"cyclic dependency.*Ca" compile_system(cycle; elements=["Ca"])

    ice = PhaseRecord("Ice", "H2O", 0., 0., Float64[], Dict("unknown" => 1.), 0., 0., 0., 0.)
    @test_throws r"Ice.*unknown" compile_system(fixture_db(SpeciesRecord[]; phases=Dict("Ice"=>ice));
                                                elements=String[], phases=["Ice"])
    mismatch = PhaseRecord("Ice", "H2O", 0., 0., Float64[], Dict("H2O" => 2.), 0., 0., 0., 0.)
    @test_throws r"Ice.*inconsistent stoichiometry" compile_system(fixture_db(SpeciesRecord[]; phases=Dict("Ice"=>mismatch));
                                               elements=String[], phases=["Ice"])
    bad = fixture_db([fixture_species("Fake", Dict("Ca+2"=>1.))])
    @test_throws r"Fake" compile_system(bad; elements=["Ca"])

    scaled = fixture_db([fixture_species("CaOH+", Dict("Ca+2"=>2., "H2O"=>2.);
                                         products=Dict("CaOH+"=>2., "H+"=>2.), logk=2.),
                         fixture_species("Ca(OH)2", Dict("CaOH+"=>1., "H2O"=>1.);
                                         products=Dict("Ca(OH)2"=>1., "H+"=>1.), logk=3.)])
    sys = compile_system(scaled; elements=["Ca"])
    @test sys.self_stoich[species_index(sys,"CaOH+")] == 2
    db = load_database(:phreeqc)
    for sys in (sys, compile_system(db; elements=["Ca","C"], phases=["Calcite"]))
        n_basis = size(sys.master_dep, 2)
        basis = collect(range(-0.3, 0.4; length=n_basis))
        activities = vcat(basis, zeros(nspecies(sys) - n_basis))
        flat_logk = zeros(nspecies(sys))
        for i in n_basis+1:nspecies(sys)
            local_logk = sys.logk_25C[i] / sys.self_stoich[i]
            activities[i] = flat_logk[i] = local_logk
            for k in sys.dep_offsets[i]:sys.dep_offsets[i+1]-1
                j = sys.dep_indices[k]
                activities[i] += sys.dep_coeffs[k] * activities[j]
                flat_logk[i] += sys.dep_coeffs[k] * flat_logk[j]
            end
        end
        @test maximum(abs, activities - (sys.master_dep * basis + flat_logk)) < 1e-13
    end
    @test sys.master_dep[species_index(sys,"Ca(OH)2"), :] == [2., -2., 0., 1.]
end
@testset "Reachability of WATEQ4F uranium complexes and polysulfides" begin
    db=load_database(:wateq4f)
    sys=compile_system(db;elements=["Al","Ca","Cl","C(4)","Cu(2)","Fe(2)","Fe(3)",
                                   "Mn(2)","Na","S(6)","U(6)","Zn"],redox_mode=:free)
    names=["(UO2)2(OH)2+2","(UO2)2OH+3","(UO2)3(CO3)6-6","(UO2)3(OH)4+2",
           "(UO2)3(OH)5+","(UO2)3(OH)7-","(UO2)4(OH)7+","S2-2","S3-2","S4-2","S5-2","S6-2"]
    for name in names
        @test species_index(sys,name) !== nothing
    end
end
