# GeoChem phase 4B-2 adaptive solver arena

## Read-only diagnostics

- Ext-10 frozen traces at 60 °C, steps 4 and 8: Newton |ΔMH| at iteration 40 is 16.83 and 32.04. The pe limit reduces α to 0.1485 and 0.0780, then Armijo backtracking halves it 8 times to 5.80e-4 and 3.05e-4. At iteration 80 the largest scaled residuals are U conservation at 0.01682 and Gibbsite complementarity at 0.03411. Water activity is about 0.9985 and the listed accepted steps use damping 0.
- At Ext-10 25 °C step 4, Armijo backtracking persists at iteration 40. Al limits the step before MH, with α=2.71e-3. The solve converges at iteration 52. Holding the 60 °C inventories fixed, continuation from 25 °C through 35/45/55/60 °C takes 7 final correction steps at each of the five difficult points.
- Stress-1 Ext-07a point 9 starts at log10(m_CO₂)=4.18. Osmotic water activity has overflowed, its residual row is −Inf, and the first nonfinite Jacobian entry lies in that row at the Cl coordinate. Point 10 starts at log10(m_Cl)=3.48 and initially limits the γ direction to 3.74e-5 in one step.
- Stress-1 Ext-07b point 13 starts at log10(m_BaSO₄)=8.65 with an oxygen balance error of about 1.79e9 mol. Trial step 20 reaches the water-activity coordinate cap of 10³ and the final scaled residual is 467.86. Recovery discards these external coordinates and reinitializes with the same physical inventories.

The diagnostic script [diagnose_4b2.jl](diagnose_4b2.jl) loads an instrumented copy from the frozen commit and compares its coordinates with the original solver.

## Four-solver measurements

| Cases | Algorithm | Passed | Median / max returned iterations | Total ms | Exact undersaturated-phase zeros | Max balance error mol | Max ΔpH | Max Δpe | Max ΔSI |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Official 192 | fb | 187/192 | 9.0 / 76 | 432.52 | 544/566 | 1.9895e-13 | 0.00010796 | 9.253e-7 | 5.344e-5 |
| Official 192 | min | 181/192 | 8.0 / 66 | 550.75 | 508/540 | 2.2737e-13 | 0.00010796 | 9.253e-7 | 2.978e-5 |
| Official 192 | xlma | 170/192 | 12.0 / 43 | 610.19 | 491/491 | 2.8422e-13 | 0.00010796 | 9.253e-7 | 2.978e-5 |
| Official 192 | adaptive | 192/192 | 8.0 / 55 | 606.51 | 588/588 | 1.9895e-13 | 0.00010796 | 9.253e-7 | 5.344e-5 |
| Stress-1 | fb | 37/64 | 10.0 / 30 | 632.27 | 3/12 | 1.5632e-13 | 5.6637e-5 | 9.5993e-9 | 3.3223e-6 |
| Stress-1 | min | 30/64 | 8.0 / 31 | 635.33 | 2/6 | 4.5741e-14 | 5.6637e-5 | 9.5993e-9 | 3.3223e-6 |
| Stress-1 | xlma | 33/64 | 13.0 / 32 | 617.65 | 8/8 | 4.2633e-14 | 5.6637e-5 | 9.5994e-9 | 3.3223e-6 |
| Stress-1 | adaptive | 64/64 | 10.0 / 30 | 734.68 | 80/80 | 1.5632e-13 | 5.6637e-5 | 1.9564e-7 | 3.3223e-6 |
| Stress-2 | fb | 54/54 | 5.0 / 9 | 17.315 | 397/403 | 9.2371e-14 | — | — | — |
| Stress-2 | min | 54/54 | 6.0 / 17 | 22.074 | 403/403 | 1.1746e-13 | — | — | — |
| Stress-2 | xlma | 54/54 | 12.0 / 15 | 31.195 | 403/403 | 2.8422e-14 | — | — | — |
| Stress-2 | adaptive | 54/54 | 5.0 / 9 | 17.845 | 403/403 | 9.2371e-14 | — | — | — |
| Stress-3 | fb | 63/63 | 5.0 / 6 | 34.364 | 453/471 | 1.4211e-14 | — | — | — |
| Stress-3 | min | 63/63 | 3.0 / 12 | 27.06 | 366/471 | 2.1316e-14 | — | — | — |
| Stress-3 | xlma | 62/63 | 20.0 / 30 | 112.04 | 464/464 | 1.6342e-13 | — | — | — |
| Stress-3 | adaptive | 63/63 | 5.0 / 6 | 33.169 | 471/471 | 1.9185e-13 | — | — | — |
| Stress-4 | fb | 23/24 | 7.0 / 22 | 51.647 | 101/106 | 3.5527e-14 | 5.6637e-5 | 1.4595e-7 | 8.5678e-6 |
| Stress-4 | min | 23/24 | 6.0 / 19 | 54.874 | 91/106 | 1.4211e-14 | 5.6637e-5 | 1.4595e-7 | 8.5678e-6 |
| Stress-4 | xlma | 21/24 | 13.0 / 35 | 62.981 | 95/95 | 1.2079e-13 | 5.6637e-5 | 1.4595e-7 | 3.3223e-6 |
| Stress-4 | adaptive | 24/24 | 7.0 / 22 | 56.022 | 110/110 | 3.5527e-14 | 5.6637e-5 | 1.9564e-7 | 8.5678e-6 |
| Warm starts 1000 | fb | 1000/1000 | 2.0 / 3 | 24.666 | 0/0 | 1.9895e-13 | — | — | — |
| Warm starts 1000 | min | 1000/1000 | 2.0 / 2 | 21.54 | 0/0 | 2.8422e-14 | — | — | — |
| Warm starts 1000 | xlma | 1000/1000 | 5.0 / 5 | 45.142 | 0/0 | 2.8422e-14 | — | — | — |
| Warm starts 1000 | adaptive | 1000/1000 | 2.0 / 3 | 25.488 | 0/0 | 1.9895e-13 | — | — | — |
| Ext-04 | fb | 48/48 | 13.0 / 25 | 75.491 | 373/376 | 4.2633e-14 | 7.352e-7 | — | 1.0548e-5 |
| Ext-04 | min | 48/48 | 12.0 / 23 | 71.518 | 364/376 | 1.35e-13 | 7.352e-7 | — | 1.0548e-5 |
| Ext-04 | xlma | 48/48 | 27.0 / 43 | 139.09 | 376/376 | 1.4211e-14 | 7.352e-7 | — | 1.0548e-5 |
| Ext-04 | adaptive | 48/48 | 13.0 / 25 | 81.824 | 376/376 | 4.2633e-14 | 7.352e-7 | — | 1.0548e-5 |
| Ext-06/20 | fb | 1/1 | 6.0 / 6 | 1.0093 | 4/4 | 4.4409e-16 | 8.478e-5 | — | 5.344e-5 |
| Ext-06/20 | min | 0/1 | — / — | 1.5674 | 0/0 | — | — | — | — |
| Ext-06/20 | xlma | 0/1 | — / — | 2.4663 | 0/0 | — | — | — | — |
| Ext-06/20 | adaptive | 1/1 | 6.0 / 6 | 1.0028 | 4/4 | 1.4211e-14 | 8.478e-5 | — | 5.344e-5 |
| Ext-09 | fb | 13/13 | 11.0 / 39 | 34.193 | 19/20 | 1.6698e-13 | 1.5341e-7 | 1.8845e-7 | 2.5045e-7 |
| Ext-09 | min | 13/13 | 11.0 / 33 | 39.294 | 19/20 | 1.0303e-13 | 1.5341e-7 | 1.8845e-7 | 2.5045e-7 |
| Ext-09 | xlma | 13/13 | 19.0 / 32 | 36.595 | 20/20 | 1.6342e-13 | 1.5341e-7 | 1.8845e-7 | 2.5045e-7 |
| Ext-09 | adaptive | 13/13 | 11.0 / 39 | 36.563 | 20/20 | 7.4607e-14 | 1.5341e-7 | 1.8845e-7 | 2.5045e-7 |
| Ext-10 60 °C/4–8 | fb | 0/5 | — / — | 190.26 | 0/0 | — | — | — | — |
| Ext-10 60 °C/4–8 | min | 0/5 | — / — | 183.54 | 0/0 | — | — | — | — |
| Ext-10 60 °C/4–8 | xlma | 0/5 | — / — | 189.38 | 0/0 | — | — | — | — |
| Ext-10 60 °C/4–8 | adaptive | 5/5 | 7.0 / 7 | 194.82 | 22/22 | 1.2612e-13 | 6.07e-7 | 5.4517e-7 | 1.3342e-6 |

The cold-start CSV retains all 205 archive records, of which 13 duplicate Ext-09 rows are untimed. Each official and stress family is warmed up in full before timing. Warm starts share the preceding grid-point coordinates. The reported total is the median across five sweeps. Exact zero counts include enabled phases with SI at least 1e-8 below their targets.

## Adaptive paths

| Test group | Path | Cases | Proportion | Median / max total iterations | Early stops | Accepted / rejected substeps |
|---|---|---:|---:|---:|---:|---:|
| Official | homotopy_general | 4 | 2.0833 | 807.0 / 839 | 74 | 21 / 10 |
| Official | homotopy_temp | 5 | 2.6042 | 593.0 / 723 | 65 | 15 / 0 |
| Official | primary_fast | 181 | 94.271 | 9.0 / 292 | 28 | 0 / 0 |
| Official | primary_thermal | 1 | 0.52083 | 27.0 / 27 | 0 | 0 / 0 |
| Official | xlma_synergy | 1 | 0.52083 | 744.0 / 744 | 16 | 4 / 0 |
| Stress | homotopy_temp | 17 | 8.2927 | 691.0 / 691 | 357 | 51 / 0 |
| Stress | primary_fast | 174 | 84.878 | 5.0 / 30 | 0 | 0 / 0 |
| Stress | primary_thermal | 1 | 0.4878 | 20.0 / 20 | 1 | 0 / 0 |
| Stress | sanitized_cold | 13 | 6.3415 | 15.0 / 94 | 6 | 0 / 0 |
| Warm starts | primary_fast | 1000 | 100.0 | 2.0 / 3 | 0 | 0 / 0 |

## Stress-4 derivative verification

| Algorithm | Smooth / degenerate boundary / failed solve | Max cond_Fx | Max normalized difference from matching-topology reference |
|---|---:|---:|---:|
| fb | 20 / 3 / 1 | 64503.0 | — |
| min | 20 / 3 / 1 | 64503.0 | 1.1616e-5 |
| xlma | 19 / 2 / 3 | 64503.0 | 4.4083e-9 |
| adaptive | 21 / 3 / 0 | 64503.0 | 7.6492e-11 |

Julia 1.12.6, 1 thread, BLAS 1 thread. Compare timings within this run only.
- [phreeqc386_freeze/cases.json](reference/phreeqc386_freeze/cases.json) `3ed6dde69fec2a5a1440fbe4edccf9d14a4f7210a277e26433f5f5d91441ef6c`
- [phreeqc386_ext2_freeze/cases.json](reference/phreeqc386_ext2_freeze/cases.json) `09b5eb0885b343b81c928c2f209e8e162b234008351c16dd3a0693d8f2504ebf`
