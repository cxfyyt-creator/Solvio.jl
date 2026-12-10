# GeoChem.jl

GeoChem is a pure Julia engine for zero-dimensional multiphase geochemical
equilibrium and stiff mineral kinetics. It targets deep reservoirs, carbon
storage, and aqueous geochemistry. The equilibrium kernel compiles a
problem-specific subset of a thermodynamic database, balances absolute moles,
and supports locally differentiable activity and phase models.

## Overview & Capabilities

- Aqueous speciation and mineral equilibria with PHREEQC, Pitzer, WATEQ4F, and
  LLNL database snapshots, with pure-gas Peng–Robinson fugacity and pressure
  corrections for aqueous species and minerals.
- Mass-action equilibrium with mineral complementarity, optional free redox,
  and adaptive recovery when a direct Newton solve stalls.
- Certified implicit derivatives for aqueous and phase observables, with
  task-owned workspaces for parallel batches. The warmed, preallocated
  activity and residual paths listed in the [validation guide](docs/validation.md)
  allocate 0 B.
- Closed partial-equilibrium mineral kinetics with native Julia rate laws,
  sourced PK2004 rates, and adaptive backward Euler or BDF2 integration.

## Quick Start

From the checkout root, instantiate the environment and start a Julia session.
The versioned manifest pins the tested Julia 1.12 environment.

~~~sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=.
~~~

**Equilibrate a 0D cell.** Let a calcium–carbonate solution exchange mass with
its finite calcite inventory.

~~~julia
using GeoChem
sys = compile_system(load_database(:phreeqc);
    elements=["Ca", "C(4)"], phases=["Calcite"], redox_mode=:nonredox)
seed = speciate(sys, Dict("Ca"=>0.002, "C(4)"=>0.002); pH=6.0)
problem = with_phases(seed, sys, Dict("Calcite"=>(0.0, 0.01)))
eq = equilibrate(sys, problem; solver=AdaptiveEquilibriumSolver())
eq.converged || error(eq.infeasible_reason)
eq.pH
~~~

**Differentiate that equilibrium.** The certificate governs access to local
derivatives.

~~~julia
sens = implicit_sensitivity(sys, eq)
sens.certificate.smooth || error(string(sens.certificate.status))
sens.dpH_du[param_index(sens.param_map, :tc)]
~~~

**Evolve a closed cell with PK2004 kinetics.** Calcite and CO₂ here are compiled
for saturation diagnostics. Calcite inventory changes through its TST rate law.

~~~julia
using GeoChem
cell = compile_system(load_database(:phreeqc);
    elements=["Ca", "C(4)"], phases=["Calcite", "CO2(g)"], redox_mode=:nonredox)
solution = speciate(cell, Dict("Ca"=>0.002, "C(4)"=>0.02); pH=4.2)
closed = add_reaction(solution, cell, Dict{String,Float64}())
law = tst_rate_law(load_kinetics_db(), "Calcite"; area=ConstantArea(0.03))
kinetics = KineticProblem(closed, (KineticMineral("Calcite", 0.02, law),))
trace = integrate_kinetics(kinetics, (0.0, 1e4); saveat=(1.0, 100.0))
trace.moles
~~~

## Verified Benchmark Summary

The tables summarize archived runs. Equilibrium comparisons use PHREEQC
3.8.6-17100 and collectively cover its four database families.

| Suite | Coverage | Maximum observed differences | Maximum GeoChem balance residual |
|---|---|---|---:|
| Locked v0.2 regression suite | 10 cases, 637 assessed comparisons, 0 failures | pH 2.2222987539066708e-7, SI 2.802775802557278e-7 | 6.225973928510141e-13 mol |
| Official extension arena, adaptive solver | 192/192 independent cold starts | pH 0.00010796, identifiable pe 9.253e-7, SI 5.344e-5 | 1.9895e-13 mol |

The first row is emitted by [package tests](test/runtests.jl). The second uses
both frozen PHREEQC extension archives. The 13 extra warm-start records refer
to shared inputs and are excluded from the independent cold-start count.
[Solver arena report](benchmarks/solver_arena/REPORT_4B2.md)

| Equilibrium backend | Official cold | Stress | Warm |
|---|---:|---:|---:|
| Fischer–Burmeister LMA–NCP (`:fb`) | 187/192 | 177/205 | 1000/1000 |
| Minimum LMA–NCP (`:min`) | 181/192 | 170/205 | 1000/1000 |
| xLMA | 170/192 | 170/205 | 1000/1000 |
| Adaptive | 192/192 | 205/205 | 1000/1000 |

### PHREEQC timing

Each row compares one PHREEQC process with GeoChem's prewarmed solve. GeoChem
inventory preparation is logged separately in the CSV. Total ratios include
PHREEQC process startup. Net ratios subtract the measured empty-process median
for that workload, approximately 0.65 s, before dividing by the GeoChem solve
time. Ratios show single-thread / four-thread GeoChem performance on the
reported machine.

| Matched workload | Points | PHREEQC total s | Empty process s | Total ratio, t1 / t4 | Startup-adjusted ratio, t1 / t4 |
|---|---:|---:|---:|---:|---:|
| Calcite–CO₂ temperature/pressure grid | 1000 | 1.3034 | 0.64969 | 39.186× / 98.113× | 19.65274× / 49.20649× |
| Pitzer evaporation | 500 | 1.54 | 0.64827 | 16.775× / 47.136× | 9.71322× / 27.29327× |
| Pyrite oxidation | 500 | 1.3594 | 0.64572 | 2.0653× / 5.0835× | 1.08422× / 2.66875× |

[Timing report](benchmarks/performance/REPORT_VS_PHREEQC.md) ·
[Raw timings](benchmarks/performance/results_vs_phreeqc.csv)

### Certified derivatives

On the 3 mol/kgw Pitzer case, implicit differentiation took 51.8 μs against
1191.1 μs for AD through four Newton updates and 1397.0 μs for Float64 central
differences. The archived ratios were 22.994× and 26.969×, respectively.

| Method | Median μs | Maximum normalized error vs 256-bit reference |
|---|---:|---:|
| Certified implicit | 51.8 | 6.2373e-11 |
| AD through Newton steps | 1191.1 | 1.595e-10 |
| Float64 central differences | 1397.0 | 0.0011094 |

Unresolved free pe suppresses pe derivatives while retaining certifiable
aqueous derivatives. The gypsum depletion band withholds a smooth certificate
where central differences can cross a phase branch.
[Derivative report](benchmarks/performance/REPORT_AD_MODES.md)

### Mineral kinetics

PHREEQC reference output was reproduced byte for byte in independent runs.
Kinetic inventory residuals include elements, oxygen, H−2O, and charge.

| Case | Matched times | Maximum ΔpH | Maximum Δpe | Maximum Δmineral mol | Maximum balance mol |
|---|---:|---:|---:|---:|---:|
| K1 Calcite PWP | 17 | 0.00054081 | — | 9.6274e-7 | 3.0004e-13 |
| K2 Five-mineral PK2004 brine | 29 | 2.8934e-5 | — | 8.7315e-7 | 3.0997e-13 |
| K3 Exhaustion and nucleation | 26 | 4.5165e-6 | — | 7.021e-7 | 3.2502e-13 |
| K4 Pyrite oxidation | 21 | 7.6644e-5 | 4.5149e-5 | 1.224e-8 | 1.2863e-13 |

K5 compares the K2 stock Jacobian at 1e8 s with a 256-bit central-difference
reference. Full-trajectory timings are from the same archived run.

| Jacobian | Maximum absolute error | Equilibrium calls | Newton iterations | Time s |
|---|---:|---:|---:|---:|
| Analytic chain | 2.6298e-15 | 4734 | 3077 | 0.49038 |
| Float64 finite differences | 4.0403e-7 | 41064 | 3430 | 3.3414 |

The raw timings give a **6.814×** speedup and an **8.67×** ratio of equilibrium
calls. [Kinetics report](test/benchmarks_kinetics/REPORT_KINETICS.md) ·
[Raw Jacobian results](test/benchmarks_kinetics/results_kinetics_jacobian.csv)

## Explicit Scope & Current Limitations

Out of scope for v0.2.0 are spatial reactive transport, surface complexation
and ion exchange, nonideal solid solutions, multicomponent gas flashing, and
interpretation of PHREEQC BASIC script text. Native Julia custom laws provide
the extension point for kinetics. The local equilibrium and kinetic source
Jacobians are suitable inputs for a separate transport simulator.

## Repository Layout & Reproducing Benchmarks

~~~text
.github/workflows/     Julia 1.10/1.12 and 1/4-thread test matrix
benchmarks/            Solver arena, performance studies, and historical scripts
database/              Four thermodynamic libraries and the PK2004 rates
docs/                  Architecture, validation, and provenance
examples/              Five standalone examples
src/                   Package implementation
test/                  Tests and PHREEQC comparisons
tools/                 Database conversion, audit, and reference utilities
~~~

Run the package tests with Python 3 on the path for the archived comparison.
A local PHREEQC executable is needed only for reference regeneration and
timing benchmarks.

~~~sh
julia --project=. -e 'using Pkg; Pkg.test()'
julia -t 4 --project=. -e 'using Pkg; Pkg.test(; julia_args=["--threads=4"])'
julia --project=. examples/01_co2_brine_hpht.jl
julia --project=. examples/02_pitzer_evaporation.jl
julia --project=. examples/03_implicit_sensitivity.jl
julia -t 4 --project=. examples/04_batch_parallel_grid.jl
julia --project=. examples/05_mineral_kinetics.jl
julia --project=. benchmarks/solver_arena/run_arena_4b1.jl
julia --project=. benchmarks/solver_arena/run_arena_4b2.jl
julia --project=. benchmarks/performance/bench_ad_modes.jl
julia -t 4 --project=. benchmarks/performance/bench_vs_phreeqc.jl
julia --project=. test/benchmarks_kinetics/run_kinetics_bench.jl
~~~

For native executable settings, extension audit commands, and output
locations, see the [benchmark guide](benchmarks/README.md) and the
[validation index](docs/validation.md). The [architecture guide](docs/architecture.md)
describes the extensive state and derivative interfaces.

## Citation & License

Cite Xinfeng Cai, *GeoChem.jl*, version 0.2.0.
Machine-readable metadata is in [CITATION.cff](CITATION.cff). GeoChem source is
distributed under the [MIT License](LICENSE). See [NOTICE](NOTICE) for USGS
PHREEQC attribution and terms and the [kinetics database](database/kinetics_pk2004.json)
for Palandri and Kharaka's rate-parameter provenance.
