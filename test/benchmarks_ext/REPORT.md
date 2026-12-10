# GeoChem v0.2 extended PHREEQC benchmark audit

Baseline commit `a0537241d967a1bda86b2e556b5d69fd8bc33039`. The local USGS PHREEQC 3.8.6-17100 generated 7 high-precision reference tables. The five case families include Ex1 with two databases and Ex17B with two mineral sets. All PHREEQC runs completed, and the 7 selected outputs matched the archived outputs byte for byte when rerun in isolated temporary directories. Julia 1.12.6 used the default LMANCPSolver with one Julia thread and one BLAS thread. All protected paths matched the baseline commit.

## Comparison setup and reproduction

- On Windows, run run.ps1 from the repository root using the command below. Choose a new RunId each time. The script generates the references, runs GeoChem, and compares the results in that order. run.ps1 sets TEMP, TMP, and the local JULIA_DEPOT_PATH. Its exit code indicates whether the audit workflow completed. The tables provide convergence status and discrepancies.
- This run used runs/phreeqc386_a053724. Each case directory reference/<ID>/ holds input.pqi, tab-separated reference.selected.csv, reference.pqo, and the original console output. cases.json records the shared inputs and reference values. provenance.json records the executable, four DAT/JSON pairs, official examples, and Julia Manifest hashes. reference_recheck.json records the input and selected-output hashes and replay results.
- steps.csv records each case, failure reason, final iteration values, conservation errors, and phase inventories. metrics.csv gives both values, the GeoChem minus PHREEQC difference, relative differences, species log10 differences, and comparison status. Blank entries indicate unavailable metrics. Values at unconverged points are for solver diagnostics.
- The shared initial conditions come from Step 0 of the official inputs run with the local PHREEQC. Inputs were rewritten in mol/kgw with 1 kg of water and fixed temperature, pressure, and prescribed pH and pe. Ex1 uses the database's U data and a single fixed pe. The multiple redox buffers and independent O(0) condition from the official input appear only in the original Step 0 archive. Ex4 uses each model's independent initial speciation by oxidation state to set N(-3)/N(5) inventories. Both start at pe 4 and then allow redox equilibration. Ex5 starts each of the six doses independently from the same inventory. Ex17B follows the official incremental sequence using the previous converged solution for continuation. The 12-solid group adds Dolomite. Ex22 uses a fixed partial-pressure equilibrium boundary with 10 mol of pure CO₂. Aqueous pressure equals the specified gas pressure, and all 44 points are solved independently. The original Ex22 closed-volume multicomponent gas reference inputs from the installation are archived separately. See the [USGS PHREEQC manual example index](https://water.usgs.gov/water-resources/software/PHREEQC/documentation/phreeqc3-html/phreeqc3-62.htm).

~~~powershell
.\test\benchmarks_ext\run.ps1 -RunId another_run
~~~

### Database consistency

The installed databases were converted read-only and compared record by record with the repository JSON. These are differences between the existing JSON and the output of the current converter. Each engine used its original database in the benchmark.

| Database | Comparison with conversion of the installed database |
|---|---|
| phreeqc | Identical |
| pitzer | Field differences in 8 species records |
| wateq4f | Differences in 14 species and 7 phase records |
| llnl | Differences in 18 species and 12 phase records |

## Results

| Case | GeoChem convergence | Comparison |
|---|---:|---|
| Ext-01a · wateq4f | 1/1 | Compiled 99/432 species. ΔI was +2.56e-8 and Δaw was −1.23e-10. The largest absolute log10 difference among comparable species was 1.72e-6 (UO2CO3). The largest absolute SI difference was 1.71e-6 (Coffinite). |
| Ext-01b · llnl | 1/1 | Compiled 125/1378 species. ΔI was +4.71e-3 and Δaw was −4.83e-5. For UO2²⁺, the log10 difference was +0.03772. SI differences were −0.06591 for Dolomite and −0.03471 for Calcite. |
| Ext-02 · 20-fold rainwater evaporation | 1/6 | Initial speciation converged. All five reaction steps reached the iteration limit. |
| Ext-03 · Pyrite oxidation | 1/7 | The initial pure-water solve converged. All six addition steps failed. |
| Ext-04 · Ex17B, 11 solids | 24/24 | Initial speciation and 23 reaction steps. The final I was 11.58424 mol/kgw, after a concentration factor of 116.35. |
| Ext-04 · With Dolomite, 12 solids | 24/24 | The final I was 11.56132 mol/kgw, after a concentration factor of 116.34. |
| Ext-05 · Constant-pressure CO₂ | 44/44 | The largest absolute C(4) error was 1.45468e-4 mol/kgw and the largest relative error was 0.00834%, both at 25 °C and 500 atm. |

### Ext-02 and Ext-03 failure details

For the five Ext-02 PHREEQC reaction steps, the maximum absolute balance errors were N 4.0e-17 mol, O 3.01e-12 mol, and H−2O 4.00e-11 mol. At the final step, W was 0.0500168042 kg, pH was 3.14831, and pe was 16.52950. Final N₂(aq) was 2.37538e-4 mol/kgw, NO₃⁻ was 1.60121e-4 mol/kgw, and NH₄⁺ was 0 in the selected output. Absolute N errors at the failed GeoChem reaction iterates reached 3.05e16–6.48e17 mol.

| Water removed (mol) | PHREEQC concentration factor | PHREEQC pe | I at the final GeoChem iterate (mol/kgw) | Final scaled residual |
|---:|---:|---:|---:|---:|
| 10.546 | 1.235 | 14.986815 | 3.86e-5 | 0.03619 |
| 21.092 | 1.613 | 15.136209 | 5.01e-5 | 0.03619 |
| 31.638 | 2.326 | 15.340515 | 7.24e-5 | 0.03619 |
| 42.184 | 4.166 | 15.665302 | 1.29e-4 | 0.03619 |
| 52.730 | 19.993 | 16.529495 | 1.85e-2 | 0.14405 |

Ext-03 had no gypsum inventory at the 30 mmol O₂ step and at the 50 mmol step it precipitated 8.97555 mmol. The gypsum values below come from the normalized local high-precision reference.

| O₂ added (mmol) | PHREEQC pe | PHREEQC gypsum (mmol) | GeoChem final scaled residual | Reason |
|---:|---:|---:|---:|---|
| 0 | −4.942227 | 0 | 4.82572 | maximum iterations exceeded |
| 1 | −4.285172 | 0 | 4.81379 | maximum iterations exceeded |
| 5 | −3.966124 | 0 | 4.80784 | maximum iterations exceeded |
| 10 | −3.811577 | 0 | 4.86644 | line search failed to decrease residual |
| 30 | −3.571594 | 0 | 5.00814 | maximum iterations exceeded |
| 50 | −3.555850 | 8.97555 | 5.96867 | line search failed to decrease residual |

Code inspection showed that the free pe solver first seeks equilibrium at fixed pe and attempts to release it only after convergence. Neither failed group yielded an identified pe. For LLNL, PHREEQC uses database-specific temperature tables and the B-dot branch, while the GeoChem revision tested here uses the common Davies/extended Debye–Hückel path. The observed differences include activity-model effects. The audit did not quantify the contributions of database conversion or species pruning.

### Ext-04 Salt precipitation sequence and errors

Both engines and both paths show Gypsum appearing at step 5 and depleting at step 21. Halite and Glauberite appear at step 10, Polyhalite at step 17, and Anhydrite at step 21. At step 10, I first exceeds 6 mol/kgw on both paths. In the 12-solid group, Dolomite is present from step 1. Neither path produces Carnallite or Bischofite.

| Path | Max absolute ΔW (kg) | Max absolute ΔpH | Max absolute ΔI (mol/kgw) | Max absolute ΔSI | Max phase inventory difference (mol) |
|---|---:|---:|---:|---:|---:|
| Official 11-solid path | 1.01e-9 | 7.35e-7 | 6.95e-6 | 1.05e-5 | 9.65e-8 |
| 12-solid path | 1.01e-9 | 7.01e-7 | 6.94e-6 | 1.05e-5 | 9.65e-8 |

### Ext-05 High-pressure range

| Temperature (°C) | Max absolute ΔC(4) (mol/kgw) | Max relative error | Pressure at max error (atm) |
|---:|---:|---:|---:|
| 25 | 1.45468e-4 | 0.00834% | 500 |
| 50 | 1.01157e-4 | 0.00656% | 500 |
| 75 | 7.82722e-5 | 0.00513% | 500 |
| 100 | 6.41805e-5 | 0.00396% | 500 |

At 25 °C and 62 and 65 atm, the C(4) differences were +1.54e-6 and +5.01e-6 mol/kgw, respectively. Across the grid, max absolute ΔpH was 2.03e-5 and max absolute Δφ was 2.45e-5. Code inspection found dimensionless Peng–Robinson constants of 0.45724 and 0.07780 in GeoChem and 0.457235 and 0.077796 in the local PHREEQC. These differences are traceable to the formulas, but the audit did not attribute the full solubility discrepancy to a single constant.
