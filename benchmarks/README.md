# Reproducing the benchmarks

Run commands from the checkout root after instantiating the Julia project.
Use one BLAS thread for comparisons with the archived timings.

## Solver arena and derivative modes

~~~sh
julia --project=. benchmarks/solver_arena/run_arena_4b1.jl
julia --project=. benchmarks/solver_arena/run_arena_4b2.jl
julia --project=. benchmarks/performance/bench_ad_modes.jl
~~~

These runners read the bundled [frozen reference data](solver_arena/reference/)
and write under `benchmarks/runs/`. Set `GEOCHEM_BENCHMARK_OUTPUT` to use another
output directory. The [Phase 4B-2 diagnostic script](solver_arena/diagnose_4b2.jl)
also reads the historical commit `fe2d6cac` from the checkout's Git history.

## Native PHREEQC runs on Windows

Use USGS PHREEQC 3.8.6-17100 and its bundled databases. Set
`GEOCHEM_PHREEQC_DIR` to the installation directory and set `TEMP` and `TMP`
to an existing directory whose path contains neither spaces nor a hash sign.
These timing and kinetics scripts use the distribution's
`bin/ClrRelease/phreeqc.exe` layout.

~~~powershell
$env:GEOCHEM_PHREEQC_DIR = 'C:\Program Files\USGS\phreeqc-3.8.6-17100-x64'
julia -t 4 --project=. benchmarks/performance/bench_vs_phreeqc.jl
julia --project=. test/benchmarks_kinetics/run_kinetics_bench.jl
~~~

The timing runner writes under `benchmarks/runs/performance/`. The kinetics
runner regenerates its report and CSVs in
[test/benchmarks_kinetics](../test/benchmarks_kinetics/), with isolated temporary
directories for PHREEQC reference replay. Use a separate checkout to retain
the committed kinetics outputs alongside a rerun.

To regenerate the official extension audits, set up Julia and Python on
PATH, choose a clean temporary directory and an unused run ID, then invoke
the provided scripts. Their launcher defaults include the original Windows
depot paths. Other setups can run the Python reference generator, Julia
geochemical runner, and Python comparator separately, with their own depot.

~~~powershell
pwsh -File test/benchmarks_ext/run.ps1 -RunId release_ext -Install $env:GEOCHEM_PHREEQC_DIR -CleanTemp $env:TEMP
pwsh -File test/benchmarks_ext2/run.ps1 -RunId release_ext2 -Install $env:GEOCHEM_PHREEQC_DIR -CleanTemp $env:TEMP
~~~

## Historical scripts

The [Gypsum NCP prototype](archive/mvp_gypsum_ncp.jl) and
[Phase 4A timing harness](archive/bench_phase4a.jl) preserve the original
experiments. Current convergence and timing claims use the arena,
performance, and kinetics evidence in the [validation index](../docs/validation.md).
