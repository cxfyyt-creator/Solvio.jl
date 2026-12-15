# Changelog

## 0.2.1 - 2026-12-15

### Changed

- The Julia package is now named Solvio. The package UUID is unchanged.
- Solver diagnostics and input errors use English throughout. The adaptive
  solver and the primary solver share the messages used for recovery.
- Benchmark reports consume the English solver messages directly.

### Added

- Regression tests distinguish an infeasible initial water mass from an early
  stop caused by excessive water activity. Both paths recover the cold solution.
- CI runs the database converter tests and all five examples, including the
  four-thread batch example.
- Added a contribution guide and issue forms for numerical discrepancies,
  bugs and feature requests.

## 0.2.0 - 2026-12-10

### Added

- Five runnable examples, architecture and validation guides, citation metadata, and cross-platform Julia CI.

### Changed

- Promoted the solver arena and performance comparisons to `benchmarks/` and bundled their frozen input manifests for clean-checkout reproduction.
- Formalized package dependency compatibility and synchronized the Julia 1.12 manifest while retaining the installed dependency versions.

## 0.2.0 development milestones

### Mineral kinetics

- Added closed partial-equilibrium kinetics with differentiable TST and custom rates, a sourced PK2004 parameter library, and adaptive BE/BDF2 integration.
- Added PHREEQC 3.8.6-17100 kinetics comparisons K1–K4 and a 256-bit derivative reference for K5.

### Phase 4B

- Added minimum-NCP and xLMA equilibrium backends alongside the Fischer–Burmeister solver.
- Introduced `AdaptiveEquilibriumSolver` with monitored recovery and homotopy, exercised against the other three solvers on official, stress, and warm-start workloads.
- Compared PHREEQC timings and measured implicit differentiation, differentiation through Newton steps, and central differences.

### v0.2-physics-freeze - 2026-12-09

- Established the compiled subgraph, extensive LMA–NCP balances, and physically certified implicit sensitivities.
- Aligned free redox and high-pressure calculations with PHREEQC and verified LLNL B-dot and Pitzer paths across the four database families.
- Preserved the ten-case v0.1 reference suite alongside two official extension suites.

See [validation evidence](docs/validation.md) and [asset provenance](docs/ASSET_MANIFEST.md).
