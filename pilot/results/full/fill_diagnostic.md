# Step 0: cell-by-cell fill diagnostic on the missing cells

Script `pilot/fill_diagnostic.py`. Reference = the full run's cell mapped to the c run's scale by an affine fit on the observed cells (Columbicola: the complete Skmer matrix, map = identity). Every number is the mean over runs of a per-run value. ρ = Spearman. Signed error = fill − reference (positive = overshoot). `*_clip` = that fill clipped into [L, U] at the same tree (a preview of M1 without re-running FastME).

## njm (60 runs, 3002 missing cells per run; between-group 1.00, with a witness 0.67)

| fill | RMSE | RMSE raw | signed | rel. signed | ρ | RMSE between | RMSE within | RMSE witness | RMSE no witness | ρ between | signed no witness |
|---|---|---|---|---|---|---|---|---|---|---|---|
| tri | 8.284 | 5.764 | 6.66 | 0.816 | 0.243 | 8.284 | - | 3.667 | 14.910 | 0.243 | 14.88 |
| cal | 1.619 | 4.887 | -0.72 | -0.069 | 0.203 | 1.619 | - | 1.547 | 1.523 | 0.203 | -0.77 |
| xia | 6.029 | 4.370 | 4.20 | 0.546 | 0.184 | 6.029 | - | 6.078 | 7.072 | 0.184 | 5.64 |
| hyb | 3.199 | 4.184 | 1.61 | 0.181 | 0.198 | 3.199 | - | 3.667 | 1.443 | 0.198 | -0.85 |
| bl | 1.730 | 4.698 | -0.56 | -0.049 | 0.525 | 1.730 | - | 1.712 | 1.569 | 0.525 | -0.04 |
| bl_clip | 1.701 | 4.713 | -0.60 | -0.052 | 0.515 | 1.701 | - | 1.653 | 1.569 | 0.515 | -0.04 |
| cal_clip | 1.688 | 4.995 | -0.83 | -0.080 | 0.203 | 1.688 | - | 1.636 | 1.523 | 0.203 | -0.77 |

RMSE by condition:

| cond | tri | cal | xia | hyb | bl | bl_clip | cal_clip |
|---|---|---|---|---|---|---|---|
| c2 | 3.811 | 1.834 | 3.859 | 3.811 | 2.088 | 2.030 | 2.001 |
| c4 | 10.796 | 1.819 | 6.475 | 3.335 | 1.923 | 1.896 | 1.864 |
| c8 | 10.245 | 1.203 | 7.754 | 2.453 | 1.179 | 1.176 | 1.200 |

Bounds (pairs with a witness): reference inside [L, U] 0.850 (below L 0.011, above U 0.140); raw full value inside 0.393. Median (U − L)/ref 0.94. Among violations, median distance outside / ref 0.115. Median ref − U -3.02, ref − L 5.09.

| cond | inside | below L | above U | rel. width | rel. excess |
|---|---|---|---|---|---|
| all | 0.850 | 0.011 | 0.140 | 0.94 | 0.115 |
| c2 | 0.817 | 0.016 | 0.170 | 0.77 | 0.145 |
| c4 | 0.813 | 0.013 | 0.175 | 0.94 | 0.130 |
| c8 | 0.920 | 0.004 | 0.076 | 1.11 | 0.069 |

## simphy (180 runs, 2489 missing cells per run; between-group 1.00, with a witness 0.79)

| fill | RMSE | RMSE raw | signed | rel. signed | ρ | RMSE between | RMSE within | RMSE witness | RMSE no witness | ρ between | signed no witness |
|---|---|---|---|---|---|---|---|---|---|---|---|
| tri | 6.508 | 4.895 | 4.55 | 0.565 | 0.312 | 6.508 | - | 2.913 | 15.379 | 0.312 | 15.35 |
| cal | 1.467 | 3.869 | -0.38 | -0.034 | 0.346 | 1.467 | - | 1.433 | 1.513 | 0.346 | -0.28 |
| xia | 5.454 | 4.084 | 4.17 | 0.556 | 0.342 | 5.454 | - | 5.347 | 6.564 | 0.342 | 5.58 |
| hyb | 2.655 | 3.092 | 1.46 | 0.172 | 0.317 | 2.655 | - | 2.913 | 1.301 | 0.317 | -0.18 |
| bl | 1.473 | 3.976 | -0.69 | -0.068 | 0.653 | 1.473 | - | 1.451 | 1.439 | 0.653 | -0.50 |
| bl_clip | 1.483 | 4.007 | -0.71 | -0.069 | 0.627 | 1.483 | - | 1.457 | 1.439 | 0.627 | -0.50 |
| cal_clip | 1.508 | 4.000 | -0.54 | -0.049 | 0.353 | 1.508 | - | 1.471 | 1.513 | 0.353 | -0.28 |

RMSE by condition:

| cond | tri | cal | xia | hyb | bl | bl_clip | cal_clip |
|---|---|---|---|---|---|---|---|
| c2_b0 | 2.924 | 1.915 | 4.121 | 2.924 | 2.163 | 2.147 | 2.089 |
| c2_b0.3 | 2.889 | 1.554 | 3.739 | 2.889 | 1.721 | 1.778 | 1.724 |
| c2_b0.6 | 2.458 | 1.147 | 3.839 | 2.458 | 1.281 | 1.392 | 1.316 |
| c4_b0 | 9.356 | 1.952 | 6.491 | 2.818 | 1.908 | 1.918 | 2.021 |
| c4_b0.3 | 8.251 | 1.548 | 6.123 | 2.819 | 1.244 | 1.244 | 1.527 |
| c4_b0.6 | 6.730 | 1.263 | 4.670 | 2.696 | 1.126 | 1.148 | 1.245 |
| c8_b0 | 9.033 | 1.113 | 8.492 | 2.332 | 1.159 | 1.148 | 1.109 |
| c8_b0.3 | 8.607 | 1.217 | 7.432 | 2.542 | 1.105 | 1.089 | 1.179 |
| c8_b0.6 | 8.326 | 1.490 | 4.179 | 2.412 | 1.553 | 1.485 | 1.369 |

Bounds (pairs with a witness): reference inside [L, U] 0.822 (below L 0.019, above U 0.163); raw full value inside 0.354. Median (U − L)/ref 0.68. Among violations, median distance outside / ref 0.093. Median ref − U -2.13, ref − L 3.78.

| cond | inside | below L | above U | rel. width | rel. excess |
|---|---|---|---|---|---|
| all | 0.822 | 0.019 | 0.163 | 0.68 | 0.093 |
| c2_b0 | 0.747 | 0.048 | 0.219 | 0.66 | 0.124 |
| c2_b0.3 | 0.657 | 0.047 | 0.306 | 0.54 | 0.105 |
| c2_b0.6 | 0.760 | 0.034 | 0.212 | 0.44 | 0.091 |
| c4_b0 | 0.747 | 0.007 | 0.247 | 0.78 | 0.138 |
| c4_b0.3 | 0.850 | 0.004 | 0.146 | 0.79 | 0.070 |
| c4_b0.6 | 0.887 | 0.005 | 0.108 | 0.51 | 0.096 |
| c8_b0 | 0.937 | 0.004 | 0.060 | 1.10 | 0.059 |
| c8_b0.3 | 0.946 | 0.007 | 0.048 | 0.84 | 0.067 |
| c8_b0.6 | 0.866 | 0.018 | 0.117 | 0.46 | 0.083 |

## astral2 (60 runs, 11992 missing cells per run; between-group 1.00, with a witness 0.64)

| fill | RMSE | RMSE raw | signed | rel. signed | ρ | RMSE between | RMSE within | RMSE witness | RMSE no witness | ρ between | signed no witness |
|---|---|---|---|---|---|---|---|---|---|---|---|
| tri | 10.567 | 8.128 | 8.62 | 0.824 | 0.258 | 10.567 | - | 4.121 | 18.519 | 0.258 | 18.48 |
| cal | 2.004 | 4.546 | -0.56 | -0.044 | 0.217 | 2.004 | - | 1.927 | 2.073 | 0.217 | -0.73 |
| xia | 8.407 | 6.978 | 5.93 | 1.580 | 0.171 | 8.407 | - | 8.524 | 10.016 | 0.171 | 7.81 |
| hyb | 3.605 | 4.508 | 1.74 | 0.166 | 0.253 | 3.605 | - | 4.121 | 2.155 | 0.253 | -0.68 |
| bl | 2.005 | 4.364 | -0.51 | -0.031 | 0.520 | 2.005 | - | 2.079 | 1.845 | 0.520 | -0.14 |
| bl_clip | 2.008 | 4.429 | -0.61 | -0.038 | 0.506 | 2.008 | - | 2.076 | 1.845 | 0.506 | -0.14 |
| cal_clip | 2.087 | 4.698 | -0.72 | -0.055 | 0.214 | 2.087 | - | 2.043 | 2.073 | 0.214 | -0.73 |

RMSE by condition:

| cond | tri | cal | xia | hyb | bl | bl_clip | cal_clip |
|---|---|---|---|---|---|---|---|
| c2 | 4.639 | 2.043 | 5.296 | 4.639 | 2.096 | 2.108 | 2.217 |
| c4 | 14.209 | 2.054 | 8.789 | 3.397 | 2.117 | 2.132 | 2.123 |
| c8 | 12.851 | 1.914 | 11.137 | 2.779 | 1.803 | 1.784 | 1.921 |

Bounds (pairs with a witness): reference inside [L, U] 0.847 (below L 0.010, above U 0.146); raw full value inside 0.526. Median (U − L)/ref 0.95. Among violations, median distance outside / ref 0.113. Median ref − U -3.60, ref − L 6.80.

| cond | inside | below L | above U | rel. width | rel. excess |
|---|---|---|---|---|---|
| all | 0.847 | 0.010 | 0.146 | 0.95 | 0.113 |
| c2 | 0.854 | 0.024 | 0.129 | 0.83 | 0.108 |
| c4 | 0.817 | 0.005 | 0.180 | 0.99 | 0.125 |
| c8 | 0.871 | 0.001 | 0.128 | 1.03 | 0.105 |

## columbicola (30 runs, 1097 missing cells per run; between-group 1.00, with a witness 0.73)

| fill | RMSE | RMSE raw | signed | rel. signed | ρ | RMSE between | RMSE within | RMSE witness | RMSE no witness | ρ between | signed no witness |
|---|---|---|---|---|---|---|---|---|---|---|---|
| tri | 0.121 | 0.121 | 0.11 | 0.963 | 0.255 | 0.121 | - | 0.086 | 0.191 | 0.255 | 0.19 |
| cal | 0.021 | 0.021 | -0.00 | -0.011 | -0.357 | 0.021 | - | 0.021 | 0.021 | -0.357 | -0.00 |
| xia | 18.970 | 18.970 | 18.28 | 160.005 | -0.420 | 18.970 | - | 17.308 | 20.627 | -0.420 | 20.19 |
| bl | 0.004 | 0.004 | 0.00 | 0.010 | 0.948 | 0.004 | - | 0.004 | 0.005 | 0.948 | 0.00 |
| bl_clip | 0.004 | 0.004 | 0.00 | 0.010 | 0.948 | 0.004 | - | 0.004 | 0.005 | 0.948 | 0.00 |
| cal_clip | 0.020 | 0.020 | -0.00 | -0.011 | -0.353 | 0.020 | - | 0.020 | 0.021 | -0.353 | -0.00 |

RMSE by condition:

| cond | tri | cal | xia | bl | bl_clip | cal_clip |
|---|---|---|---|---|---|---|
| c2 | 0.086 | 0.020 | 21.443 | 0.003 | 0.003 | 0.020 |
| c4 | 0.137 | 0.021 | 19.745 | 0.004 | 0.004 | 0.021 |
| c8 | 0.139 | 0.021 | 15.723 | 0.004 | 0.004 | 0.021 |

Bounds (pairs with a witness): reference inside [L, U] 1.000 (below L 0.000, above U 0.000); raw full value inside 1.000. Median (U − L)/ref 1.53. Among violations, median distance outside / ref 0.000. Median ref − U -0.09, ref − L 0.09.

| cond | inside | below L | above U | rel. width | rel. excess |
|---|---|---|---|---|---|
| all | 1.000 | 0.000 | 0.000 | 1.53 | 0.000 |
| c2 | 1.000 | 0.000 | 0.000 | 1.55 | 0.000 |
| c4 | 1.000 | 0.000 | 0.000 | 1.60 | 0.000 |
| c8 | 1.000 | 0.000 | 0.000 | 1.45 | 0.000 |

