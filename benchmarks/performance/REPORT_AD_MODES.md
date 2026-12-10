# Three methods for equilibrium derivatives

The methods use the same extensive parameters: temperature, pressure, elements, oxygen, H−2O, charge, and phase targets. Observables include water mass, pH, ionic strength, water activity, certifiable pe, aqueous species, phase amounts, and SI.

The 256-bit reference recomputes local equilibrium with an independent finite-difference Jacobian while holding the small central residual fixed. Unrolled AD differentiates through four generic Newton steps from the same center, using nested ForwardDiff for Jacobians. Central FD recomputes nonlinear equilibrium on both sides in Float64 and includes columns that cross a phase boundary in the error.
In the dilute Fe case with unidentifiable pe, unrolled AD retains the free pe coordinate. Central FD and the BigFloat reference fix the degenerate gauge and compare only identifiable observables. Each method is warmed up before 5 timing and allocation measurements. The table reports medians.

| Scenario | Method | Max error | Max normalized difference | μs | Bytes | Time / implicit | Finite columns | Phase-crossing columns | FD h/10 normalized difference | Status |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 gypsum-anhydrite | implicit | 2.0023e-8 | 2.587e-11 | 26.2 | 32965.0 | 1.0 | 9/9 | 0 | — | reduced_smooth |
| 1 gypsum-anhydrite | unrolled | 0.026777 | 6.9987e-7 | 152.0 | 563110.0 | 5.8015 | 9/9 | 0 | — | finite-program |
| 1 gypsum-anhydrite | central_fd | 8079.9 | 0.0028389 | 269.3 | 341030.0 | 10.279 | 9/9 | 0 | 2.8638e-5 | central |
| 2 calcite-CO2-PR | implicit | 1.279e-13 | 5.6621e-15 | 21.0 | 31941.0 | 1.0 | 9/9 | 0 | — | reduced_smooth |
| 2 calcite-CO2-PR | unrolled | 1.9185e-13 | 6.9944e-15 | 132.9 | 541900.0 | 6.3286 | 9/9 | 0 | — | finite-program |
| 2 calcite-CO2-PR | central_fd | 2.1073e-6 | 2.1073e-6 | 266.5 | 332230.0 | 12.69 | 9/9 | 0 | 3.6973e-5 | central |
| 3 Pitzer-3m | implicit | 2.8871e-8 | 6.2373e-11 | 51.8 | 44970.0 | 1.0 | 11/11 | 0 | — | smooth |
| 3 Pitzer-3m | unrolled | 0.00027468 | 1.595e-10 | 1191.1 | 1.6043e6 | 22.994 | 11/11 | 0 | — | finite-program |
| 3 Pitzer-3m | central_fd | 289.58 | 0.0011094 | 1397.0 | 680210.0 | 26.969 | 11/11 | 0 | 1.1366e-5 | central |
| 4a gypsum-below | implicit | — | — | 8.8 | 9239.0 | 1.0 | 0/8 | 0 | — | degenerate_boundary |
| 4a gypsum-below | unrolled | 0.0002902 | 0.0002902 | 103.7 | 453070.0 | 11.784 | 8/8 | 0 | — | finite-program |
| 4a gypsum-below | central_fd | 19.629 | 0.49814 | 175.6 | 305320.0 | 19.955 | 8/8 | 2 | 0.48141 | phase-branch-crossed |
| 4b gypsum-above | implicit | — | — | 5.6 | 9255.0 | 1.0 | 0/8 | 0 | — | degenerate_boundary |
| 4b gypsum-above | unrolled | 7.122 | 9.8935e-5 | 93.5 | 453070.0 | 16.696 | 8/8 | 0 | — | finite-program |
| 4b gypsum-above | central_fd | 19.636 | 0.49814 | 199.0 | 311700.0 | 35.536 | 8/8 | 3 | 0.48141 | phase-branch-crossed |
| 5 Fe-dilute-full-pe | implicit | 1.4552e-10 | 6.7724e-15 | 18.5 | 31532.0 | 1.0 | 7/7 | 0 | — | reduced_smooth |
| 5 Fe-dilute-full-pe | unrolled | 106870.0 | 42750.0 | 102.4 | 458520.0 | 5.5351 | 7/7 | 0 | — | finite-program |
| 5 Fe-dilute-full-pe | central_fd | 0.0023047 | 0.0023047 | 190.4 | 272490.0 | 10.292 | 7/7 | 0 | 0.0023047 | central |

Errors are scaled by max(1, absolute reference derivative). An independent h/10 rerun tests step-size sensitivity and is excluded from the timings. A missing entry means no finite derivative was available to compare. BigFloat results on either side of the boundary give the local slope on that branch.
