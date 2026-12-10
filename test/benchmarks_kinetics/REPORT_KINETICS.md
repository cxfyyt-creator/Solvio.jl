# GeoChem differentiable mineral kinetics benchmarks

GeoChem PEA/BDF2 and local USGS PHREEQC 3.8.6-17100/CVODE use the same initial mol/kgw, temperature, pressure, chemical formulas, and mineral inventories. Each high-precision reference table reproduced byte for byte in a separate run. GeoChem timings exclude JIT warmup. PHREEQC timings include one process startup.

| Scenario | Time points | Max ΔpH | Max Δpe | Max Δn mol | Max element, O, H−2O, and charge balance error mol | Accepted / rejected steps | GeoChem s | PHREEQC s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| K1 | 17 | 0.00054081 | — | 9.6274e-7 | 3.0004e-13 | 82/0 | 0.021985 | 0.9384 |
| K2 | 29 | 2.8934e-5 | — | 8.7315e-7 | 3.0997e-13 | 547/5 | 0.49513 | 1.2542 |
| K3 | 26 | 4.5165e-6 | — | 7.021e-7 | 3.2502e-13 | 256/9 | 0.07877 | 1.0173 |
| K4 | 21 | 7.6644e-5 | 4.5149e-5 | 1.224e-8 | 1.2863e-13 | 56/0 | 0.096794 | 0.96782 |

- K1 and K3 use the distributed calcite PWP rate law. K2 uses the same PK2004 TST parameters and CO₂ fugacity proxy for the carbonate mechanism in both engines. K4 uses the distributed Williamson–Rimstidt pyrite oxidation law and fast-equilibrium Goethite. The inventory balance is the largest absolute GeoChem closure error across accepted steps. K4's max Δn includes Goethite.
- K1 max ΔCa 9.6281e-7 mol/kgw and max ΔSI(Calcite) 0.0018194.
- K3 PHREEQC last positive and first zero Calcite inventory checkpoints: 1778.3 / 3162.3 s.
- K4 free pe certified at 21 / 21 checkpoints. Max ΔFe 3.7689e-18, ΔS(VI) 2.448e-8 mol/kgw, and max ΔGoethite 1.224e-8 mol.
- K1 high-precision reference SHA-256 `8ee22cb746914977acf43c15a85b93ef8369f6da8b0afa9f7960f67eccfe7aa9`, warnings 0, exhaustion events Union{Nothing, Float64}[nothing], maximum growth from zero initial inventory 0.0 mol, minimum / maximum accepted step 0.1 / 6221.260899491835 s.
- K2 high-precision reference SHA-256 `91402d5f8bdf17f88300dab92a5e0456c55113860c23b8fd29ada31b68132469`, warnings 0, exhaustion events Union{Nothing, Float64}[nothing, nothing, nothing, nothing, nothing], maximum growth from zero initial inventory 0.0006512632988154219 mol, minimum / maximum accepted step 0.04091717015235041 / 2.039667693494929e6 s.
- K3 high-precision reference SHA-256 `7864169e73d1c7909a34727635f20b09fd706f5df79932ac0c271f7cc9949b27`, warnings 0, exhaustion events Union{Nothing, Float64}[2077.84024719175, nothing], maximum growth from zero initial inventory 0.014883297345325142 mol, minimum / maximum accepted step 0.003125 / 241127.45032418682 s.
- K4 high-precision reference SHA-256 `f98531281c9eede65f05ebdde7f36dbcff1e4c024c6a88aaeb0714bdc7ede576`, warnings 0, exhaustion events Union{Nothing, Float64}[nothing], maximum growth from zero initial inventory 0.0 mol, minimum / maximum accepted step 0.1 / 11962.857833267477 s.

## K5 Jacobians for the stiff case

| Method | Max absolute difference from 256-bit central differences | Max relative difference (floor 1e-12) | Equilibrium calls | Newton iterations | Accepted / rejected steps | s |
|---|---:|---:|---:|---:|---:|---:|
| analytic | 2.6298e-15 | 8.4999e-14 | 4734 | 3077 | 547/5 | 0.49038 |
| finite_difference | 4.0403e-7 | 0.0034073 | 41064 | 3430 | 548/4 | 3.3414 |

Accuracy is compared at K2 t=1.0e8 s. The 256-bit reference recomputes the same local equilibrium using an independent central-difference Jacobian, holding the small residual offset of the Float64 center point fixed.

PK2004 parameter source: [USGS OFR 2004-1068](https://pubs.usgs.gov/publication/ofr20041068). Julia 1.12.6, 1 thread, BLAS 1 thread. PHREEQC executable SHA-256 `0582a09222788d3def5b18a1ea0cc88f31147aa0294303a94bad41f342d6f9a2`, database SHA-256 `3be63aa92ab61fffd70e4bdf39e488bc32c1c1eaa71e1b41a4bf2fd33c1f5624`.
