# GeoChem / PHREEQC 3.8.6-17100 绝对耗时

A 方解石–CO₂ 温压网格 1000 点，B Pitzer 混盐去水 500 点，C 黄铁矿氧化 500 点。各点独立冷启动。A 在高于 100 °C 时从 6 atm 起扫，以维持液相。

| 工作负载 | 执行方式 | 中位 s | μs / 点 | 点 / s | 相对 PHREEQC |
|---|---|---:|---:|---:|---:|
| A | PHREEQC | 1.3034 | 1303.4 | 767.24 | 1.0 |
| A | PHREEQC empty startup | 0.64969 | 649690.0 | 1.5392 | 1.0 |
| A | GeoChem t1 solve | 0.033261 | 33.261 | 30065.0 | 39.186 |
| A | GeoChem t1 solve + full implicit | 0.049385 | 49.385 | 20249.0 | 26.392 |
| A | GeoChem t4 solve | 0.013284 | 13.284 | 75277.0 | 98.113 |
| A | GeoChem t4 solve + full implicit | 0.019208 | 19.208 | 52061.0 | 67.854 |
| B | PHREEQC | 1.54 | 3079.9 | 324.68 | 1.0 |
| B | PHREEQC empty startup | 0.64827 | 648270.0 | 1.5426 | 1.0 |
| B | GeoChem t1 solve | 0.091801 | 183.6 | 5446.5 | 16.775 |
| B | GeoChem t1 solve + full implicit | 0.11864 | 237.28 | 4214.5 | 12.98 |
| B | GeoChem t4 solve | 0.032671 | 65.341 | 15304.0 | 47.136 |
| B | GeoChem t4 solve + full implicit | 0.040689 | 81.379 | 12288.0 | 37.847 |
| C | PHREEQC | 1.3594 | 2718.7 | 367.82 | 1.0 |
| C | PHREEQC empty startup | 0.64572 | 645720.0 | 1.5486 | 1.0 |
| C | GeoChem t1 solve | 0.65821 | 1316.4 | 759.64 | 2.0653 |
| C | GeoChem t1 solve + full implicit | 0.69034 | 1380.7 | 724.28 | 1.9691 |
| C | GeoChem t4 solve | 0.26741 | 534.82 | 1869.8 | 5.0835 |
| C | GeoChem t4 solve + full implicit | 0.27441 | 548.82 | 1822.1 | 4.9537 |

每个 PHREEQC 工作负载为一次可执行程序调用，空输入基线单列且未减除。PHREEQC 批次内部包含初始液配分，GeoChem 的相同库存准备单列于 CSV，求解与全参数隐式微分各自 JIT 预热后测 5 次，BLAS 均为单线程。

| 负载 | 误差 <1e-4 | 串并行逐位一致 | 最大 ΔpH | 最大 Δpe | 最大 ΔI | 最大 ΔSI | 最大相量差 mol |
|---|---:|---:|---:|---:|---:|---:|---:|
| A | 1000/1000 | 1000/1000 | 2.8526e-6 | — | 4.8302e-7 | 3.9847e-11 | 2.4349e-5 |
| B | 500/500 | 500/500 | 1.4723e-7 | — | 3.6339e-6 | 7.5768e-7 | 1.9498e-6 |
| C | 500/500 | 500/500 | 7.8132e-8 | 1.1688e-7 | 3.5092e-8 | 2.9076e-7 | 8.7342e-9 |

任一主要观测量超过绝对阈值的工况均保留；存在未通过工况时，耗时比描述运行负载，不能当作同精度加速比。完整逐点差值包括水质量和水活度。

Julia 1.12.6；PHREEQC executable SHA-256 `0582a09222788d3def5b18a1ea0cc88f31147aa0294303a94bad41f342d6f9a2`。
- `phreeqc.dat` SHA-256 `3be63aa92ab61fffd70e4bdf39e488bc32c1c1eaa71e1b41a4bf2fd33c1f5624`
- `pitzer.dat` SHA-256 `c3f441bea195bc85322bceed9b3d31bab300a7a725dc9e811523970d124fb7fa`
