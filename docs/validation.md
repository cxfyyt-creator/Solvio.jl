# Validation and reproducibility

The benchmarks use PHREEQC 3.8.6-17100. Four database families are represented
across the suite. Counts, physical error bounds, and timings refer to the
specific run and input archive in the linked evidence.

## Equilibrium validation

| Suite | Evidence |
|---|---|
| Ten migrated cases | [Locked cases](../test/benchmarks/cases.json), [tolerances](../test/benchmarks/tolerances.json), [high-precision references](../test/benchmarks/phreeqc_ref/), and [test entry](../test/test_benchmarks_10cases.jl). Package tests print 637 assessed comparisons and zero failures. |
| Official extensions, first batch | [Historical audit](../test/benchmarks_ext/REPORT.md), [audit runner](../test/benchmarks_ext/run.ps1), and [frozen cases](../benchmarks/solver_arena/reference/phreeqc386_freeze/cases.json) used in the arena. The historical audit predates the later physical fixes and adaptive solver. |
| Official extensions, second batch | [Audit runner](../test/benchmarks_ext2/run.ps1), [report generator](../test/benchmarks_ext2/make_report.py), and [frozen cases](../benchmarks/solver_arena/reference/phreeqc386_ext2_freeze/cases.json). Generated audit reports and CSVs live under the selected run directory. |
| Four-solver arena | [Phase 4B-1 report](../benchmarks/solver_arena/REPORT_4B1.md), [official CSV](../benchmarks/solver_arena/results_4b1_official_cold.csv), and [stress CSV](../benchmarks/solver_arena/results_4b1_stress.csv). |
| Adaptive equilibrium | [Phase 4B-2 report](../benchmarks/solver_arena/REPORT_4B2.md) and [four-solver CSV](../benchmarks/solver_arena/results_4b2_comparison.csv). Adaptive converged on 192/192 independent official cold starts, 205/205 stress points, and 1000/1000 warm starts. |

The two [arena reference bundles](../benchmarks/solver_arena/reference/)
preserve case inputs, PHREEQC provenance, and deterministic replay checks
byte for byte. The extended audit paths listed in the historical reports
describe original native runs. Separate focused tests assert 0 B after
warm-up for the regular, chloride and chloride-free Pitzer, and LLNL activity
or residual paths covered by the suite, including the reported Dual cases.

## Performance and derivatives

- [PHREEQC timing report](../benchmarks/performance/REPORT_VS_PHREEQC.md) and
  [raw CSV](../benchmarks/performance/results_vs_phreeqc.csv) cover the
  Calcite–CO₂ temperature/pressure grid, Pitzer evaporation and Pyrite
  oxidation. Startup is measured with an empty process in each workload.
  Net PHREEQC speed ratios in the README use the unrounded CSV medians.
- [AD modes report](../benchmarks/performance/REPORT_AD_MODES.md) and
  [raw CSV](../benchmarks/performance/results_ad_modes.csv) compare implicit
  derivatives, AD through four Newton updates, and centered nonlinear
  re-solves with an independent 256-bit local reference. The gypsum boundary
  and dilute free-pe cases show the certification behavior.

## Kinetics

[Report K1–K5](../test/benchmarks_kinetics/REPORT_KINETICS.md) ·
[235 time/mineral comparisons](../test/benchmarks_kinetics/results_kinetics.csv) ·
[Jacobian CSV](../test/benchmarks_kinetics/results_kinetics_jacobian.csv) ·
[Reproduction entry](../test/benchmarks_kinetics/run_kinetics_bench.jl)

K1 uses PHREEQC's built-in PWP Calcite law. K2 uses matched PK2004 rates and
surface formulas in a closed 60 °C, 100 atm brine through 1e8 s. K3 exercises
Calcite exhaustion and Gypsum nucleation. K4 couples Pyrite oxidation with
fast Goethite and certified free pe. K5 compares the K2 analytical and
Float64 finite-difference stock Jacobians against a 256-bit local reference.
The largest reported GeoChem inventory residual among K1–K4 is
3.2502e-13 mol.

See the [run commands](../benchmarks/README.md) and
[thermodynamic database provenance](ASSET_MANIFEST.md).
