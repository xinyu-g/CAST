# Evaluation grid (replicates 4-13): 480 datasets

## Mean nRF by condition (failures excluded; failure counts in parentheses)

| Condition | n | Density | ASTRAL | ASTRID-2 fixed + calibrated | Calibrated fill + FastME | ASTRID-2 fixed | wASTRID | BioNJ* | NJ* | MVR* | Quartets + wQMC (partial) | Quartets + wQMC (full) | ASTRID-2 released |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| c2_b0 | 40 | 0.69 | 0.113 | 0.202 | 0.216 | 0.281 | 0.285 | 0.243 | 0.242 | 0.246 | 0.238 | 0.222 | 0.988 |
| c2_b0.3 | 40 | 0.71 | 0.101 | 0.185 | 0.203 | 0.243 | 0.238 | 0.219 | 0.219 | 0.224 | 0.240 | 0.251 | 0.990 |
| c2_b0.6 | 40 | 0.80 | 0.090 | 0.139 | 0.140 | 0.166 | 0.152 | 0.178 | 0.175 | 0.175 | 0.175 | 0.183 | 0.996 |
| c4_b0 | 40 | 0.36 | 0.203 | 0.338 | 0.319 | 0.424 | 0.467 | 0.327 | 0.331 (1) | 0.339 (1) | 0.396 | 0.388 | 0.948 |
| c4_b0.3 | 40 | 0.41 | 0.168 | 0.315 | 0.298 | 0.355 | 0.328 | 0.332 (3) | 0.333 (3) | 0.336 (1) | 0.402 | 0.439 | 0.973 |
| c4_b0.6 | 40 | 0.59 | 0.138 | 0.217 | 0.215 | 0.248 | 0.240 | 0.381 (5) | 0.374 (4) | 0.376 | 0.264 | 0.302 | 0.982 |
| c8_b0 | 40 | 0.20 | 0.298 | 0.464 | 0.415 | 0.467 | 0.486 | 0.514 (13) | 0.514 (14) | 0.516 (15) | 0.560 | 0.531 | 0.930 |
| c8_b0.3 | 40 | 0.25 | 0.270 | 0.402 | 0.375 | 0.419 | 0.412 | 0.532 (32) | 0.570 (34) | 0.571 (27) | 0.462 | 0.574 | 0.937 |
| c8_b0.6 | 40 | 0.47 | 0.194 | 0.291 | 0.289 | 0.312 | 0.296 | 0.683 (33) | 0.653 (31) | 0.680 (27) | 0.329 | 0.442 | 0.951 |
| uniform40 | 40 | 1.00 | 0.086 | 0.096 | 0.095 | 0.096 | 0.097 | 0.095 | 0.098 | 0.095 | 0.100 | 0.100 | 0.096 |
| nute55 | 40 | 1.00 | 0.067 | 0.063 | 0.063 | 0.063 | 0.063 | 0.058 | 0.059 | 0.060 | 0.062 | 0.062 | 0.063 |
| nute95 | 40 | 1.00 | 0.184 | 0.099 | 0.099 | 0.099 | 0.099 | 0.096 | 0.096 | 0.101 | 0.105 | 0.105 | 0.099 |

## Paired differences over all study-combination datasets (negative = first method better)

| Comparison | n | Mean diff | 95% CI | Better / tie / worse |
|---|---|---|---|---|
| ASTRID-2 fixed + calibrated vs ASTRID-2 fixed | 360 | -0.040 | [-0.047, -0.034] | 248 / 37 / 75 |
| Calibrated fill + FastME vs ASTRID-2 fixed | 360 | -0.049 | [-0.055, -0.044] | 290 / 46 / 24 |
| ASTRID-2 fixed vs ASTRID-2 released | 360 | -0.642 | [-0.659, -0.624] | 360 / 0 / 0 |
| BioNJ* vs ASTRID-2 fixed | 274 | +0.006 | [-0.007, +0.020] | 141 / 16 / 117 |
| Quartets + wQMC (partial) vs BioNJ* | 274 | +0.001 | [-0.010, +0.013] | 106 / 16 / 152 |
| Quartets + wQMC (partial) vs ASTRID-2 fixed | 360 | +0.017 | [+0.008, +0.025] | 150 / 15 / 195 |
| Quartets + wQMC (partial) vs Quartets + wQMC (full) | 360 | -0.030 | [-0.038, -0.021] | 216 / 12 / 132 |
| ASTRID-2 fixed + calibrated vs ASTRAL | 360 | +0.109 | [+0.102, +0.116] | 10 / 6 / 344 |

### By ils

| ils | Comparison | n | Mean diff | 95% CI |
|---|---|---|---|---|
| high | ASTRID-2 fixed + calibrated vs ASTRID-2 fixed | 180 | -0.068 | [-0.078, -0.059] |
| high | Calibrated fill + FastME vs ASTRID-2 fixed | 180 | -0.073 | [-0.082, -0.064] |
| mod | ASTRID-2 fixed + calibrated vs ASTRID-2 fixed | 180 | -0.012 | [-0.019, -0.006] |
| mod | Calibrated fill + FastME vs ASTRID-2 fixed | 180 | -0.026 | [-0.031, -0.021] |

### By gt

| gt | Comparison | n | Mean diff | 95% CI |
|---|---|---|---|---|
| est | ASTRID-2 fixed + calibrated vs ASTRID-2 fixed | 180 | -0.038 | [-0.047, -0.029] |
| est | Calibrated fill + FastME vs ASTRID-2 fixed | 180 | -0.054 | [-0.062, -0.046] |
| true | ASTRID-2 fixed + calibrated vs ASTRID-2 fixed | 180 | -0.042 | [-0.051, -0.033] |
| true | Calibrated fill + FastME vs ASTRID-2 fixed | 180 | -0.045 | [-0.053, -0.038] |

## H1: configuration beyond density (least squares, fixed ASTRID-2 and calibrated ASTRID-2)

| Method | n | R^2 density-only | R^2 + number of studies | Coefficient c=4 | Coefficient c=8 |
|---|---|---|---|---|---|
| ASTRID-2 fixed | 360 | 0.828 | 0.841 | -0.051 | -0.078 |
| ASTRID-2 fixed + calibrated | 360 | 0.887 | 0.888 | -0.004 | +0.007 |
| ASTRAL | 360 | 0.779 | 0.792 | -0.001 | +0.037 |
