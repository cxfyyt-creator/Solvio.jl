@testset "Database records and classification" begin
    counts = (
        (:phreeqc, (232, 17, 40, 1, 1), 50, 77),
        (:pitzer, (36, 10, 27, 1, 1), 28, 72),
        (:wateq4f, (359, 17, 54, 1, 1), 66, 319),
        (:llnl, (1325, 17, 34, 1, 1), 225, 1215),
    )
    kinds = (:aqueous, :exchange, :surface, :solvent, :electron)
    for (name, expected, masters, phases) in counts
        db = load_database(name)
        @test db isa Database
        @test db.name == string(name) && db.source_file == db.name * ".dat"
        @test db.schema_version == "0.2"
        @test map(kind -> count(sp -> sp.kind === kind, values(db.species)), kinds) == expected
        @test (length(db.master_species), length(db.phases)) == (masters, phases)
        @test db.pitzer_mode == (name === :pitzer)
        @test db.species["CaX2"].kind == :exchange && db.species["Hfo_wOH"].kind == :surface
        @test db.species["H2O"].kind == :solvent && db.species["e-"].kind == :electron
        @test db.species["H+"].is_master
        @test db.redox_parents["S(+6)"] == "S"
        @test db.phases["Gypsum"].formula == "CaSO4:2H2O"
        @test db.phases["H2O(g)"].aqueous_stoich == Dict("H2O" => 1.0)
        @test db.species["SO4-2"].kind == :aqueous
        @test load_database(name) === db
        @test load_database(name; cache=false) !== db
    end
    for name in (:phreeqc, :wateq4f, :llnl)
        copper_db = load_database(name)
        @test copper_db.master_species["Cu(+1)"] == ["Cu+"]
        @test copper_db.species["Cu+"].is_master
        copper = compile_system(copper_db; elements=["Cu(1)"])
        @test copper.species_names[4] == "Cu+"
    end
    db = load_database(:phreeqc)
    @test db.redox_parents["Fe(+2)"] == "Fe"
    @test db.species["OH-"].reaction_products == Dict("OH-" => 1.0, "H+" => 1.0)
    @test db.species["OH-"].vm_units == "cm3/mol"
    @test db.species["OH-"].analytic_coeffs[5] == 0.0
    @test db.phases["CO2(g)"].t_c == 304.2
    @test db.phases["Calcite"].vm == 36.9
    @test db.phases["Calcite"].delta_h ≈ -9.610648

    llnl = load_database(:llnl)
    @test llnl.redox_parents["S(-2)"] == "S"
    @test llnl.species["S2-2"].mole_balance == Dict("S(-2)2" => 1.0)
    term = only(llnl.species["S2O6-2"].add_logk)
    @test (term.name, term.coefficient) == ("Log_K_O2", 0.5)
    @test occursin("log_k", llnl.named_expressions[term.name])
    @test llnl.species["N2"].kind == :aqueous

    pitzer = load_database(:pitzer)
    param = first(pitzer.pitzer_params)
    @test length(pitzer.pitzer_params) == 264
    @test param isa PitzerParamRecord && !ismutabletype(typeof(param))
    @test (param.typ, param.species, param.coeffs) == ("b0", ["B(OH)4-", "K+"], [0.035])
    @test_throws ArgumentError load_database(:unknown)
end

@testset "Custom JSON, strict phase fields, and cache invalidation" begin
    data = Dict(
        "name" => "tiny",
        "source_file" => "tiny.dat",
        "schema_version" => "0.2",
        "master_species" => [],
        "species" => [],
        "phases" => [Dict(
            "name" => "Ice", "formula" => "H2O",
            "aqueous_stoich" => Dict("H2O" => 1.0),
            "analytic" => Dict("coeffs" => [0.0, 0.01]),
        )],
    )
    mktempdir() do dir
        path = joinpath(dir, "db.json")
        write(path, JSON3.write(data))
        first_db = load_database(path)
        @test first_db.phases["Ice"].analytic_coeffs == [0.0, 0.01]
        @test load_database(joinpath(dir, ".", "db.json")) === first_db

        original_mtime = mtime(path)
        sleep(1.1)
        data["name"] = "updated"
        write(path, JSON3.write(data))
        @test mtime(path) != original_mtime
        second_db = load_database(path)
        @test second_db.name == "updated" && second_db !== first_db
        @test load_database(path) === second_db
        @test first_db.name == "tiny"

        for (field, invalid) in (("formula", nothing), ("formula", "  "), ("aqueous_stoich", nothing))
            broken = deepcopy(data)
            phase = only(broken["phases"])
            if invalid === nothing
                delete!(phase, field)
            else
                phase[field] = invalid
            end
            write(path, JSON3.write(broken))
            @test_throws ArgumentError load_database(path; cache=false)
        end
    end
end
