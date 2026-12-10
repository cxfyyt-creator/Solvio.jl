# GeoChem phase 4B-1 solver arena

The two PHREEQC 3.8.6-17100 archives contain 205 case records. The Ext-09 warm-start subset contains 13 records that share their inputs and reference values with cold starts. The CSV retains those mappings. Duplicate rows marked `counted=false` are excluded from timings. The statistics cover 192 independent cold-start cases.
The three backends share the compiled system, absolute inventories, and physical acceptance criteria. A single warmed solve includes internal restarts and free pe trials. Independent physical verification is excluded. Iteration counts are from the final accepted attempt. The final accepted step and scaled residual are reported separately for failures. NCP uses a row-equilibrated residual norm. For xLMA failures the norm includes barrier complementarity. Phase switches count iterates crossing equality of scaled phase amount and undersaturation.

## Official cases

| Algorithm | Passed / cases | Failure rate | Median / max iterations | Total ms | Max balance error mol | Max ΔpH | Max Δpe | Max ΔSI |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| fb | 187/192 | 2.6% | 9.0 / 76 | 730.85 | 1.9895e-13 | 0.00010796 | 9.253e-7 | 5.344e-5 |
| min | 181/192 | 5.73% | 8.0 / 66 | 769.46 | 2.2737e-13 | 0.00010796 | 9.253e-7 | 2.978e-5 |
| xlma | 170/192 | 11.46% | 12.0 / 43 | 2202.5 | 2.8422e-13 | 0.00010796 | 9.253e-7 | 2.978e-5 |

Counts across all 205 original archive records, including duplicate mappings

- `fb` 200/205

- `min` 194/205

- `xlma` 183/205

| Cases | Algorithm | Passed / cases | Median / max iterations | Final I / aw | Failed steps |
|---|---|---:|---:|---:|---|
| Ext-04 original and dolomite variant | fb | 48/48 | 13.0 / 25 | — | — |
| Ext-04 original and dolomite variant | min | 48/48 | 12.0 / 23 | — | — |
| Ext-04 original and dolomite variant | xlma | 48/48 | 27.0 / 43 | — | — |
| Ext-06 step 20 | fb | 1/1 | 6.0 / 6 | 4.0001 / 0.90606 | — |
| Ext-06 step 20 | min | 0/1 | — / — | 16.659 / 1.049 | ext06/20 |
| Ext-06 step 20 | xlma | 0/1 | — / — | 11.419 / 0.87074 | ext06/20 |
| Ext-09 | fb | 13/13 | 11.0 / 39 | — | — |
| Ext-09 | min | 13/13 | 11.0 / 33 | — | — |
| Ext-09 | xlma | 13/13 | 19.0 / 32 | — | — |
| Ext-10 60 °C | fb | 4/9 | 7.0 / 12 | — | ext10_60/4, ext10_60/5, ext10_60/6, ext10_60/7, ext10_60/8 |
| Ext-10 60 °C | min | 4/9 | 7.0 / 13 | — | ext10_60/4, ext10_60/5, ext10_60/6, ext10_60/7, ext10_60/8 |
| Ext-10 60 °C | xlma | 4/9 | 15.5 / 26 | — | ext10_60/4, ext10_60/5, ext10_60/6, ext10_60/7, ext10_60/8 |
| Ext-10 60 °C steps 4–8 | fb | 0/5 | — / — | — | ext10_60/4, ext10_60/5, ext10_60/6, ext10_60/7, ext10_60/8 |
| Ext-10 60 °C steps 4–8 | min | 0/5 | — / — | — | ext10_60/4, ext10_60/5, ext10_60/6, ext10_60/7, ext10_60/8 |
| Ext-10 60 °C steps 4–8 | xlma | 0/5 | — / — | — | ext10_60/4, ext10_60/5, ext10_60/6, ext10_60/7, ext10_60/8 |

## Numerical stress tests

### Stress-1

| Algorithm | Passed / cases | Failure rate | Median / max iterations | Total ms | Max balance error mol | Max ΔpH | Max Δpe | Max ΔSI |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| fb | 37/64 | 42.19% | 10.0 / 30 | 1017.1 | 1.5632e-13 | 5.6637e-5 | 9.5993e-9 | 3.3223e-6 |
| min | 30/64 | 53.12% | 8.0 / 31 | 644.95 | 4.5741e-14 | 5.6637e-5 | 9.5993e-9 | 3.3223e-6 |
| xlma | 33/64 | 48.44% | 13.0 / 32 | 1257.5 | 4.2633e-14 | 5.6637e-5 | 9.5994e-9 | 3.3223e-6 |

### Stress-2

| Algorithm | Passed / cases | Failure rate | Median / max iterations | Total ms | Max balance error mol | Max ΔpH | Max Δpe | Max ΔSI |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| fb | 54/54 | 0.0% | 5.0 / 9 | 16.147 | 9.2371e-14 | — | — | — |
| min | 54/54 | 0.0% | 6.0 / 17 | 20.067 | 1.1746e-13 | — | — | — |
| xlma | 54/54 | 0.0% | 12.0 / 15 | 27.841 | 2.8422e-14 | — | — | — |

### Stress-3

| Algorithm | Passed / cases | Failure rate | Median / max iterations | Total ms | Max balance error mol | Max ΔpH | Max Δpe | Max ΔSI |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| fb | 63/63 | 0.0% | 5.0 / 6 | 31.909 | 1.4211e-14 | — | — | — |
| min | 63/63 | 0.0% | 3.0 / 12 | 31.631 | 2.1316e-14 | — | — | — |
| xlma | 62/63 | 1.59% | 20.0 / 30 | 111.78 | 1.6342e-13 | — | — | — |

### Stress-4

| Algorithm | Passed / cases | Failure rate | Median / max iterations | Total ms | Max balance error mol | Max ΔpH | Max Δpe | Max ΔSI |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| fb | 23/24 | 4.17% | 7.0 / 22 | 51.1 | 3.5527e-14 | 5.6637e-5 | 1.4595e-7 | 8.5678e-6 |
| min | 23/24 | 4.17% | 6.0 / 19 | 55.11 | 1.4211e-14 | 5.6637e-5 | 1.4595e-7 | 8.5678e-6 |
| xlma | 21/24 | 12.5% | 13.0 / 35 | 64.24 | 1.2079e-13 | 5.6637e-5 | 1.4595e-7 | 3.3223e-6 |

| Algorithm | Stress-1 largest perturbation | Stress-2 max relative trace balance error | Stress-3 exact undersaturated-phase zeros | Stress-3 max undersaturated phase amount mol | Stress-3 median / max phase switches |
|---|---:|---:|---:|---:|---:|
| fb | 4/16 | 8.14e-13 | 453/471 | 3.8317e-13 | 0.0 / 2 |
| min | 4/16 | 0.0021358 | 366/471 | 3.4863e-25 | 0.0 / 2 |
| xlma | 4/16 | 3.4667e-13 | 464/464 | 0.0 | 1.0 / 4 |

An enabled phase is undersaturated when its SI offset from the target is below −1e-8. Relative trace balance error is measured only for independent conservation rows with elemental inventories at most 2.1e-10 mol.

| Algorithm | Differentiability certificate counts | Max cond_Fx | Comparisons on matching topology | Max absolute derivative difference | Max normalized derivative difference |
|---|---|---:|---:|---:|---:|
| fb | degenerate_boundary=3, smooth=20, solve_failed=1 | 64503.0 | 0 | — | — |
| min | degenerate_boundary=3, smooth=20, solve_failed=1 | 64503.0 | 20 | 181880.0 | 1.1616e-5 |
| xlma | degenerate_boundary=2, smooth=19, solve_failed=3 | 64503.0 | 19 | 0.003418 | 4.4083e-9 |

The first smooth certificate at each point serves as the reference. Comparisons require matching pe status, phase certificates, and finite parameter matrices. Differences are divided by max(1, absolute derivative magnitudes from both results).

## Failure clusters

Stagnation is characterized by the last accepted step, returned iteration count, and residual. Iteration limits and rejected line-search steps are observed outcomes. The final state alone cannot identify the full iteration trajectory.

| Test family | Case | Algorithm | Final reason | Count | Median iterations | Median last step | Median final residual |
|---|---|---|---|---:|---:|---:|---:|
| Official | ext06 | min | water activity outside feasible thermodynamic domain | 1 | 9.0 | 1.0 | 2.8542e-13 |
| Official | ext06 | min | maximum iterations exceeded | 1 | 80.0 | 1.4171e-9 | 0.29728 |
| Official | ext06 | xlma | interior-point line search failed to decrease residual | 1 | 33.0 | 3.5895e-16 | 8.8607 |
| Official | ext06 | xlma | maximum interior-point iterations exceeded | 11 | 80.0 | 0.010159 | 0.2021 |
| Official | ext10_25 | min | maximum iterations exceeded | 4 | 80.0 | 0.0002876 | 0.010767 |
| Official | ext10_25 | xlma | maximum interior-point iterations exceeded | 5 | 80.0 | 0.00023444 | 0.018153 |
| Official | ext10_60 | fb | maximum iterations exceeded | 5 | 80.0 | 0.00014463 | 0.025649 |
| Official | ext10_60 | min | maximum iterations exceeded | 5 | 80.0 | 0.00018894 | 0.012675 |
| Official | ext10_60 | xlma | maximum interior-point iterations exceeded | 5 | 80.0 | 0.00019687 | 0.013849 |
| Stress-1 | ext07a | fb | maximum iterations exceeded | 3 | 80.0 | 5.5728e-5 | 155.82 |
| Stress-1 | ext07a | fb | nonfinite residual Jacobian | 4 | 0.0 | — | — |
| Stress-1 | ext07a | min | maximum iterations exceeded | 4 | 80.0 | 2.9066e-5 | 161.87 |
| Stress-1 | ext07a | min | nonfinite residual Jacobian | 4 | 0.0 | — | — |
| Stress-1 | ext07a | xlma | maximum interior-point iterations exceeded | 3 | 80.0 | 5.7958e-5 | 155.26 |
| Stress-1 | ext07a | xlma | nonfinite interior-point Jacobian | 4 | 0.0 | — | — |
| Stress-1 | ext07b | fb | line search failed to decrease residual | 1 | 71.0 | 1.0075e-10 | 467.18 |
| Stress-1 | ext07b | fb | maximum iterations exceeded | 3 | 80.0 | 3.3466e-10 | 467.86 |
| Stress-1 | ext07b | min | water activity outside feasible thermodynamic domain | 4 | 58.5 | 1.2093e-9 | 5.9917e-12 |
| Stress-1 | ext07b | min | line search failed to decrease residual | 3 | 40.0 | 3.2435e-10 | 5.4368e-9 |
| Stress-1 | ext07b | min | maximum iterations exceeded | 3 | 80.0 | 4.0379e-9 | 56.323 |
| Stress-1 | ext07b | xlma | interior-point line search failed to decrease residual | 6 | 19.5 | 3.4025e-14 | 44.774 |
| Stress-1 | ext07b | xlma | maximum interior-point iterations exceeded | 2 | 80.0 | 2.2247e-12 | 50.661 |
| Stress-1 | ext10_60 | fb | maximum iterations exceeded | 16 | 80.0 | 0.0001259 | 0.034107 |
| Stress-1 | ext10_60 | min | maximum iterations exceeded | 16 | 80.0 | 0.00016681 | 0.014584 |
| Stress-1 | ext10_60 | xlma | maximum interior-point iterations exceeded | 16 | 80.0 | 0.00016088 | 0.014984 |
| Stress-3 | sulfate_20C | xlma | interior-point final state failed pure-phase and conservation checks | 1 | 32.0 | 1.0 | 3.7632e-11 |
| Stress-4 | ext06 | xlma | interior-point line search failed to decrease residual | 1 | 33.0 | 3.5895e-16 | 8.8607 |
| Stress-4 | ext10_60 | fb | maximum iterations exceeded | 1 | 80.0 | 0.0001259 | 0.034107 |
| Stress-4 | ext10_60 | min | maximum iterations exceeded | 1 | 80.0 | 0.00016681 | 0.014584 |
| Stress-4 | ext10_60 | xlma | maximum interior-point iterations exceeded | 1 | 80.0 | 0.00016088 | 0.014984 |
| Stress-4 | sulfate_20C | xlma | interior-point final state failed pure-phase and conservation checks | 1 | 32.0 | 1.0 | 3.7632e-11 |

## Phase 4B-2 solver-switch candidates

- `fb` had 28 line-search or iteration-limit cases, with median final accepted step 0.0001259. A separate `min` solve passed 0 of those cases.
- `fb` had 28 line-search or iteration-limit cases, with median final accepted step 0.0001259. A separate `xlma` solve passed 0 of those cases.
- `min` had 36 line-search or iteration-limit cases, with median final accepted step 0.00016681. A separate `fb` solve passed 8 of those cases.
- `xlma` had 49 line-search or iteration-limit cases, with median final accepted step 0.00016088. A separate `fb` solve passed 21 of those cases.
- Record consecutive step reductions and residual decrease rates together, then validate live switching. For phase-free systems, xLMA uses the shared aqueous Newton solver. Near a phase boundary, check SI, exact zeroing, and certificate classification first. Report derivatives at degenerate boundaries separately.

## Reproduction

- Julia 1.12.6, 1 thread, BLAS 1 thread, LBTConfig([ILP64] libopenblas64_.dll).
- Git HEAD at runtime `7ee627fff87c33c2363cf67dd77dc8034cdb713e`. SHA-256 values record the scripts and archives used for the original acceptance run. Script links point to the relocated files; the historical runtime hashes are preserved.
- Common settings: max_iter=80, tol=1e-11, ncp_scale=1, pe_error_tol=1e-4. xLMA uses an initial barrier of 1e-4, a floor of 1e-15, and a fraction-to-the-boundary coefficient of 0.995.
- Method reference: [Leal et al. (2016)](https://geg.ethz.ch/publications/computational-methods-for-reactive-transport-model).
- [phreeqc386_freeze/cases.json](reference/phreeqc386_freeze/cases.json) `3ed6dde69fec2a5a1440fbe4edccf9d14a4f7210a277e26433f5f5d91441ef6c`
- [phreeqc386_freeze/provenance.json](reference/phreeqc386_freeze/provenance.json) `a325482ddf5add664020ad45d294db3798dc0e6ac1e9b6430cf87ef41cfd90d5`
- [phreeqc386_freeze/reference_recheck.json](reference/phreeqc386_freeze/reference_recheck.json) `58f9e8c3fcc0c8e75b34c5f576d9faa12cbdea06fe606c958d5bed76803c2d7f`
- [phreeqc386_ext2_freeze/cases.json](reference/phreeqc386_ext2_freeze/cases.json) `09b5eb0885b343b81c928c2f209e8e162b234008351c16dd3a0693d8f2504ebf`
- [phreeqc386_ext2_freeze/provenance.json](reference/phreeqc386_ext2_freeze/provenance.json) `a4a04dd3e04318406e1f4e489219085b7f85bafbc78e7e4346f761335c74c224`
- [phreeqc386_ext2_freeze/reference_recheck.json](reference/phreeqc386_ext2_freeze/reference_recheck.json) `9484913bf859ede6427eee37941a370edb185a9bf13164ad97bda6c45360580c`
- `Manifest-v1.12.toml` `f2361e908acf8a71aad3f44abfc9868cf1836c22b82dafbcf8d8aecc113d409e`
- `src/residual.jl` `75a9f9315e63ebc63366892ecf8d37b87a8e44d88feb1dffea30257e96e96f68`
- `src/solver.jl` `7180a8ccf4a8a146f471d7953699a49adec4aa84b1e34f9f721f966376139e4e`
- `src/solver_xlma.jl` `7d6d1394c5b061db96265426940acd1ff61f7cf55ebf7b5ff753781470f9ede0`
- [inputs.jl](inputs.jl) `8441e02e9b162f8f25dea4d28a2666ea64dc4631fe026bb36977b8af6679dc2a`
- [run_arena_4b1.jl](run_arena_4b1.jl) `692940cf20bc1a554b28ef200536b5b5b553c1424e1b4b493fe2abe7eb62cd0d`
- [report.jl](report.jl) `6b96186162d0f97e7ba8291f30981bcab127b441525dd058fabad338a8c32a1b`
