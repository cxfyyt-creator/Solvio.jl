using Test
using JSON3

@testset "GeoChem module loading" begin
    @test_logs min_level=Base.CoreLogging.Warn @eval using GeoChem
    @test nameof(GeoChem) === :GeoChem
end

@testset "Four database snapshots" begin
    database_dir = joinpath(@__DIR__, "..", "database")
    expected_counts = (
        ("phreeqc", (50, 291, 77)),
        ("pitzer", (28, 75, 72)),
        ("wateq4f", (66, 432, 319)),
        ("llnl", (225, 1378, 1215)),
    )
    for (name, counts) in expected_counts
        @testset "$name" begin
            database = JSON3.read(read(joinpath(database_dir, name * ".json"), String))
            @test database.schema_version == "0.2"
            @test (length(database.master_species), length(database.species),
                   length(database.phases)) == counts
        end
    end
end

include("test_database.jl")
include("test_subgraph.jl")

include("test_thermo.jl")
include("test_activity.jl")

include("test_solver.jl")
include("test_benchmarks_10cases.jl")
include("phase4a_helpers.jl")
include("test_sensitivity.jl")
include("test_batch.jl")
include("test_solver_xlma.jl")
include("test_solver_adaptive.jl")
include("test_kinetics.jl")
