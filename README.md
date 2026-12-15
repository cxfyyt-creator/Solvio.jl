<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/solvio-logo-dark.svg">
    <img alt="Solvio.jl" src="docs/assets/solvio-logo.svg" width="460">
  </picture>
</p>

<p align="center">
  <img src="docs/assets/lang-en-active.svg" alt="English" width="96" height="30">
  <a href="README.zh-CN.md"><img src="docs/assets/lang-zh.svg" alt="简体中文" width="96" height="30"></a>
</p>

<p align="center">
  <strong>Geochemical equilibrium, implicit sensitivities and mineral kinetics in Julia</strong>
</p>

<p align="center">
  <a href="#quick-start">Quick start</a> ·
  <a href="#examples">Examples</a> ·
  <a href="docs/architecture.md">Architecture</a> ·
  <a href="docs/validation.md">Validation</a> ·
  <a href="benchmarks/README.md">Benchmarks</a>
</p>

How much calcite dissolves when a brine warms up? How sensitive is the final pH to temperature? **Solvio.jl** solves the chemistry of a well-mixed cell and computes local derivatives of its equilibrium state. Use it for a single water sample, a threaded parameter sweep or the chemical step in a larger simulation.

Solvio compiles the species and reactions reachable from your choice of elements and phases. You can reuse that system across cells, vary the aqueous composition and track finite mineral inventories in moles. The core runs in Julia with bundled thermodynamic data.

## Quick start

Use Julia 1.10 or later. Install the development version from GitHub in your Julia environment.

```julia
using Pkg
Pkg.add(url="https://github.com/cxfyyt-creator/Solvio.jl.git", rev="main")
```

**Upgrading from GeoChem.jl?** The package UUID is unchanged. Replace `using GeoChem` with `using Solvio` and update qualified calls such as `GeoChem.speciate`. If your environment lists `GeoChem` as a direct dependency, remove that entry with `Pkg.rm("GeoChem")` before adding Solvio.

### Equilibrate water with calcite

Start with dissolved calcium and inorganic carbon at pH 6. Give the water access to 0.01 mol of calcite at a target saturation index of zero. The starting pH sets the initial speciation and can change as the mineral reacts.

```julia
using Solvio

db = load_database(:phreeqc)
system = compile_system(db;
    elements = ["Ca", "C(4)"],
    phases = ["Calcite"],
    redox_mode = :nonredox)

water = speciate(system, Dict("Ca" => 0.002, "C(4)" => 0.002); pH = 6.0)
cell = with_phases(water, system, Dict("Calcite" => (0.0, 0.01)))
eq = equilibrate(system, cell; solver = AdaptiveEquilibriumSolver())
eq.converged || error(eq.infeasible_reason)
@show eq.pH
```

This cell equilibrates at pH 7.154.

### Check the temperature response

Continue in the same session. A mineral that has just disappeared can respond differently to warming and cooling. Inspect the derivative certificate before using a slope in a Newton update or parameter fit.

```julia
response = implicit_sensitivity(system, eq)
@show response.certificate.status
if response.certificate.smooth
    temperature = param_index(response.param_map, :tc)
    @show response.dpH_du[temperature]  # pH units per degree Celsius
end
```

Here the certificate is `:smooth` and the local pH slope is approximately −0.0131 per °C. The [sensitivity example](examples/03_implicit_sensitivity.jl) shows how to handle a response that the solver withholds.

## Examples

| Question | Julia example | Method |
| --- | --- | --- |
| How does pressure affect dissolved CO₂? | [CO₂ in brine](examples/01_co2_brine_hpht.jl) | Pure-gas Peng–Robinson fugacity |
| What precipitates as water evaporates? | [Concentrated brine](examples/02_pitzer_evaporation.jl) | Pitzer activities and finite mineral stocks |
| Which derivatives can I use? | [Local sensitivities](examples/03_implicit_sensitivity.jl) | Implicit differentiation and phase checks |
| How do I solve many cells? | [Parallel grid](examples/04_batch_parallel_grid.jl) | Per-task workspaces |
| How fast does a mineral react? | [Mineral kinetics](examples/05_mineral_kinetics.jl) | Partial equilibrium with adaptive implicit integration |

## Choosing a chemical model

The bundled snapshots are `:phreeqc`, `:wateq4f`, `:llnl` and `:pitzer`. The database determines available species, activity parameters and mineral reactions. Check phase names and oxidation states when switching databases.

Equilibrium minerals can dissolve until their stock runs out or precipitate when supersaturated. For a rate-controlled mineral, use its saturation index to drive a kinetic law and keep its inventory under kinetic control. The [architecture guide](docs/architecture.md) explains how the aqueous and solid inventories enter each calculation.

**Scope of v0.2.** Solvio supplies local chemistry and its Jacobians for coupling to a transport solver. Spatial transport, surface complexation, ion exchange, nonideal solid solutions, multicomponent gas flashes and PHREEQC BASIC interpretation are outside this release. You can provide custom rate laws in Julia.

## Run from source

```sh
git clone https://github.com/cxfyyt-creator/Solvio.jl.git
cd Solvio.jl
julia --project=. -e "using Pkg; Pkg.instantiate()"
julia --project=. examples/01_co2_brine_hpht.jl
julia --project=. -t 4 examples/04_batch_parallel_grid.jl
julia --project=. test/runtests.jl
```

The test suite uses Python 3 to compare results against archived PHREEQC outputs. Running the Julia examples requires no PHREEQC installation. To regenerate reference results or reproduce timings, see the [benchmark instructions](benchmarks/README.md). The [validation guide](docs/validation.md) describes the comparison tolerances and limitations. Historical reports and data retain the original GeoChem name.

## The name and the mark

The name Solvio draws inspiration from both mathematical solutions and chemical solutions, reflecting the intersection of numerical computation and aqueous geochemistry.

Its logo brings together a structured computational grid and continuous geological contours. The grid represents numerical discretization, while the flowing curves evoke geological formations, subsurface flow, and reactive transport. Their shared boundary symbolizes the connection between continuous physical processes and their discrete mathematical representations. The three colored dots acknowledge the Julia scientific computing ecosystem.

## Citation and license

Cite the software using [CITATION.cff](CITATION.cff) and record the commit used in your calculations. Solvio.jl is distributed under the [MIT License](LICENSE). See [NOTICE](NOTICE) for USGS attribution and terms, [database tools](tools/README.md) for conversion details and the [kinetic parameter library](database/kinetics_pk2004.json) for the Palandri–Kharaka data sources.
