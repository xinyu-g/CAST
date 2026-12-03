# Step 0: cell-by-cell fill diagnostic on the missing cells

Script `pilot/fill_diagnostic.py`. Reference = the full run's cell mapped to the c run's scale by an affine fit on the observed cells (Columbicola: the complete Skmer matrix, map = identity). Every number is the mean over runs of a per-run value. ρ = Spearman. Signed error = fill − reference (positive = overshoot). `*_clip` = that fill clipped into [L, U] at the same tree (a preview of M1 without re-running FastME).

## njm (60 runs, 3002 missing cells per run; between-group 1.00, with a witness 0.67)

| fill | RMSE | RMSE raw | signed | rel. signed | ρ | RMSE between | RMSE within | RMSE witness | RMSE no witness | ρ between | signed no witness |
|---|---|---|---|---|---|---|---|---|---|---|---|
| tri | 8.148 | 5.611 | 6.47 | 0.817 | 0.247 | 8.148 | - | 3.545 | 14.728 | 0.247 | 14.70 |
| cal | 1.596 | 4.994 | -0.63 | -0.061 | 0.156 | 1.596 | - | 1.545 | 1.479 | 0.156 | -0.72 |
| xia | 6.238 | 4.464 | 4.43 | 0.596 | 0.153 | 6.238 | - | 6.272 | 7.443 | 0.153 | 6.06 |
| hyb | 3.085 | 4.263 | 1.53 | 0.176 | 0.206 | 3.085 | - | 3.545 | 1.374 | 0.206 | -0.70 |
| bl | 1.735 | 4.796 | -0.54 | -0.046 | 0.522 | 1.735 | - | 1.728 | 1.572 | 0.522 | 0.00 |
| bl_clip | 1.713 | 4.818 | -0.57 | -0.048 | 0.505 | 1.713 | - | 1.700 | 1.572 | 0.505 | 0.00 |
| cal_clip | 1.686 | 5.129 | -0.77 | -0.074 | 0.163 | 1.686 | - | 1.646 | 1.479 | 0.163 | -0.72 |

RMSE by condition:

| cond | tri | cal | xia | hyb | bl | bl_clip | cal_clip |
|---|---|---|---|---|---|---|---|
| c2 | 3.743 | 1.820 | 3.820 | 3.743 | 2.116 | 2.064 | 2.053 |
| c4 | 10.650 | 1.798 | 6.511 | 3.177 | 1.884 | 1.874 | 1.840 |
| c8 | 10.053 | 1.169 | 8.383 | 2.336 | 1.207 | 1.200 | 1.166 |

Bounds (pairs with a witness): reference inside [L, U] 0.834 (below L 0.019, above U 0.150); raw full value inside 0.352. Median (U − L)/ref 0.91. Among violations, median distance outside / ref 0.111. Median ref − U -2.82, ref − L 4.84.

| cond | inside | below L | above U | rel. width | rel. excess |
|---|---|---|---|---|---|
| all | 0.834 | 0.019 | 0.150 | 0.91 | 0.111 |
| c2 | 0.794 | 0.033 | 0.180 | 0.74 | 0.130 |
| c4 | 0.792 | 0.019 | 0.192 | 0.90 | 0.131 |
| c8 | 0.916 | 0.007 | 0.078 | 1.08 | 0.071 |

## astral2 (60 runs, 11992 missing cells per run; between-group 1.00, with a witness 0.64)

| fill | RMSE | RMSE raw | signed | rel. signed | ρ | RMSE between | RMSE within | RMSE witness | RMSE no witness | ρ between | signed no witness |
|---|---|---|---|---|---|---|---|---|---|---|---|
| tri | 10.471 | 7.988 | 8.47 | 0.822 | 0.259 | 10.471 | - | 3.996 | 18.414 | 0.259 | 18.38 |
| cal | 2.001 | 4.619 | -0.49 | -0.038 | 0.205 | 2.001 | - | 1.938 | 2.041 | 0.205 | -0.64 |
| xia | 8.984 | 7.383 | 6.52 | 1.781 | 0.155 | 8.984 | - | 9.044 | 10.696 | 0.155 | 8.56 |
| hyb | 3.506 | 4.562 | 1.63 | 0.158 | 0.256 | 3.506 | - | 3.996 | 2.070 | 0.256 | -0.68 |
| bl | 2.036 | 4.489 | -0.58 | -0.033 | 0.525 | 2.036 | - | 2.108 | 1.839 | 0.525 | -0.15 |
| bl_clip | 2.044 | 4.562 | -0.67 | -0.040 | 0.512 | 2.044 | - | 2.105 | 1.839 | 0.512 | -0.15 |
| cal_clip | 2.084 | 4.786 | -0.67 | -0.052 | 0.205 | 2.084 | - | 2.050 | 2.041 | 0.205 | -0.64 |

RMSE by condition:

| cond | tri | cal | xia | hyb | bl | bl_clip | cal_clip |
|---|---|---|---|---|---|---|---|
| c2 | 4.548 | 2.082 | 5.648 | 4.548 | 2.193 | 2.214 | 2.274 |
| c4 | 14.139 | 2.119 | 8.955 | 3.292 | 2.088 | 2.123 | 2.165 |
| c8 | 12.725 | 1.801 | 12.349 | 2.678 | 1.828 | 1.797 | 1.812 |

Bounds (pairs with a witness): reference inside [L, U] 0.833 (below L 0.015, above U 0.156); raw full value inside 0.497. Median (U − L)/ref 0.93. Among violations, median distance outside / ref 0.114. Median ref − U -3.42, ref − L 6.61.

| cond | inside | below L | above U | rel. width | rel. excess |
|---|---|---|---|---|---|
| all | 0.833 | 0.015 | 0.156 | 0.93 | 0.114 |
| c2 | 0.839 | 0.036 | 0.135 | 0.81 | 0.109 |
| c4 | 0.799 | 0.007 | 0.196 | 0.96 | 0.127 |
| c8 | 0.861 | 0.002 | 0.137 | 1.01 | 0.107 |

