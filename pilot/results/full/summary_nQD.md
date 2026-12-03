# Full experiments: nQD

481 runs (njm: 200, nute: 240, onekp: 41); 0 excluded for too few groups.

### Mean error by dataset and condition (F = failures)

| Dataset | Cond | n | Missing | ASTRAL-III | Asteroid | Two-stage | Calibrated fill-in | Calibrated ASTRID-2 (Python) | ASTRID-2 fixed + calibrated | ASTRID-2 fixed | ASTRID-2 released | BioNJ* | NJ* | MVR* |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| njm | c2 | 40 | 0.33 | 0.124 | 0.188 | 0.135 | 0.253 | 0.235 | 0.238 | 0.286 | 0.454 | 0.295 | 0.296 | 0.267 |
| njm | c4 | 40 | 0.66 | 0.198 | 0.427 | 0.279 | 0.423 | 0.466 | 0.467 | 0.441 | 0.329 | 0.447 (1F) | 0.441 | 0.445 |
| njm | c8 | 40 | 0.80 | 0.172 | 0.476 | 0.254 | 0.366 | 0.439 | 0.446 | 0.353 | 0.226 | 0.411 (12F) | 0.405 (10F) | 0.402 (11F) |
| njm | full | 40 | 0.00 | 0.041 | 0.054 | 0.054 | 0.053 | 0.053 | 0.055 | 0.055 | 0.055 | 0.046 | 0.052 | 0.045 |
| njm | u2 | 40 | 0.00 | 0.058 | 0.054 | 0.054 | 0.065 | 0.065 | 0.064 | 0.064 | 0.064 | 0.055 | 0.063 | 0.058 |
| nute | c2 | 80 | 0.24 | 0.139 | 0.134 | 0.139 | 0.269 | 0.256 | 0.296 | 0.286 | 0.447 | 0.315 | 0.307 | 0.290 |
| nute | full | 80 | 0.00 | 0.056 | 0.056 | 0.056 | 0.059 | 0.059 | 0.058 | 0.058 | 0.058 | 0.056 | 0.058 | 0.057 |
| nute | u2 | 80 | 0.00 | 0.112 | 0.106 | 0.107 | 0.114 | 0.114 | 0.117 | 0.117 | 0.117 | 0.115 | 0.115 | 0.114 |
| onekp | c2 | 10 | 0.11 | 0.028 | 0.023 | 0.015 | 0.054 | 0.029 | 0.070 | 0.068 | 0.474 | 0.104 | 0.070 | 0.062 |
| onekp | c4 | 10 | 0.42 | 0.080 | 0.210 | 0.130 | 0.208 | 0.217 | 0.201 | 0.222 | 0.437 | 0.257 | 0.270 | 0.233 |
| onekp | c8 | 10 | 0.75 | 0.225 | 0.372 | 0.234 | 0.338 | 0.359 | 0.359 | 0.357 | 0.411 | 0.288 (5F) | 0.265 (6F) | 0.298 (5F) |
| onekp | full | 1 | 0.00 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| onekp | u2 | 10 | 0.00 | 0.019 | 0.012 | 0.011 | 0.014 | 0.014 | 0.015 | 0.015 | 0.015 | 0.011 | 0.008 | 0.006 |

## H1a: matrix incompleteness


### Masked minus unmasked error

| Dataset | Cond | Mask | Method | Mean diff [95% CI] | Fails after mask |
|---|---|---|---|---|---|
| njm | c2 | between25 | NJ* | +0.001 [-0.013, +0.014] (n=40) | 0 |
| njm | c2 | between25 | BioNJ* | +0.000 [-0.015, +0.017] (n=40) | 0 |
| njm | c2 | between25 | MVR* | +0.002 [-0.009, +0.012] (n=40) | 0 |
| njm | c2 | between25 | Calibrated ASTRID-2 (Python) | +0.014 [-0.003, +0.034] (n=40) | 0 |
| njm | c2 | between50 | NJ* | -0.009 [-0.022, +0.004] (n=40) | 0 |
| njm | c2 | between50 | BioNJ* | +0.000 [-0.014, +0.015] (n=40) | 0 |
| njm | c2 | between50 | MVR* | -0.004 [-0.015, +0.006] (n=40) | 0 |
| njm | c2 | between50 | Calibrated ASTRID-2 (Python) | +0.007 [-0.016, +0.030] (n=40) | 0 |
| njm | c2 | uniform25 | NJ* | -0.000 [-0.008, +0.008] (n=40) | 0 |
| njm | c2 | uniform25 | BioNJ* | +0.003 [-0.004, +0.012] (n=40) | 0 |
| njm | c2 | uniform25 | MVR* | +0.002 [-0.002, +0.007] (n=40) | 0 |
| njm | c2 | uniform25 | Calibrated ASTRID-2 (Python) | +0.001 [-0.013, +0.014] (n=40) | 0 |
| njm | c2 | uniform50 | NJ* | -0.000 [-0.010, +0.010] (n=40) | 0 |
| njm | c2 | uniform50 | BioNJ* | -0.000 [-0.009, +0.010] (n=40) | 0 |
| njm | c2 | uniform50 | MVR* | +0.002 [-0.003, +0.007] (n=40) | 0 |
| njm | c2 | uniform50 | Calibrated ASTRID-2 (Python) | +0.009 [-0.006, +0.026] (n=40) | 0 |
| njm | c4 | between25 | NJ* | -0.000 [-0.012, +0.011] (n=40) | 0 |
| njm | c4 | between25 | BioNJ* | +0.009 [+0.001, +0.018] (n=39) | 0 |
| njm | c4 | between25 | MVR* | -0.001 [-0.011, +0.009] (n=40) | 0 |
| njm | c4 | between25 | Calibrated ASTRID-2 (Python) | -0.001 [-0.013, +0.011] (n=40) | 0 |
| njm | c4 | between50 | NJ* | +0.003 [-0.012, +0.019] (n=35) | 5 |
| njm | c4 | between50 | BioNJ* | +0.003 [-0.013, +0.019] (n=36) | 4 |
| njm | c4 | between50 | MVR* | -0.005 [-0.017, +0.007] (n=39) | 1 |
| njm | c4 | between50 | Calibrated ASTRID-2 (Python) | -0.009 [-0.023, +0.005] (n=40) | 0 |
| njm | c4 | uniform25 | NJ* | +0.006 [-0.003, +0.015] (n=40) | 0 |
| njm | c4 | uniform25 | BioNJ* | -0.005 [-0.013, +0.005] (n=38) | 1 |
| njm | c4 | uniform25 | MVR* | -0.002 [-0.008, +0.004] (n=40) | 0 |
| njm | c4 | uniform25 | Calibrated ASTRID-2 (Python) | +0.002 [-0.008, +0.012] (n=40) | 0 |
| njm | c4 | uniform50 | NJ* | +0.000 [-0.010, +0.011] (n=40) | 0 |
| njm | c4 | uniform50 | BioNJ* | -0.000 [-0.010, +0.009] (n=38) | 1 |
| njm | c4 | uniform50 | MVR* | -0.001 [-0.009, +0.008] (n=40) | 0 |
| njm | c4 | uniform50 | Calibrated ASTRID-2 (Python) | +0.008 [+0.000, +0.016] (n=40) | 0 |
| njm | c8 | between25 | NJ* | -0.010 [-0.035, +0.011] (n=26) | 12 |
| njm | c8 | between25 | BioNJ* | -0.005 [-0.024, +0.014] (n=25) | 12 |
| njm | c8 | between25 | MVR* | +0.003 [-0.017, +0.023] (n=23) | 15 |
| njm | c8 | between25 | Calibrated ASTRID-2 (Python) | +0.013 [+0.001, +0.024] (n=40) | 0 |
| njm | c8 | between50 | NJ* | +0.036 [+0.016, +0.054] (n=27) | 12 |
| njm | c8 | between50 | BioNJ* | +0.046 [+0.022, +0.069] (n=22) | 15 |
| njm | c8 | between50 | MVR* | +0.036 [+0.015, +0.057] (n=21) | 15 |
| njm | c8 | between50 | Calibrated ASTRID-2 (Python) | +0.019 [+0.006, +0.033] (n=40) | 0 |
| njm | c8 | uniform25 | NJ* | +0.009 [-0.010, +0.029] (n=27) | 10 |
| njm | c8 | uniform25 | BioNJ* | +0.004 [-0.014, +0.023] (n=28) | 12 |
| njm | c8 | uniform25 | MVR* | +0.000 [-0.016, +0.017] (n=28) | 11 |
| njm | c8 | uniform25 | Calibrated ASTRID-2 (Python) | +0.003 [-0.008, +0.012] (n=40) | 0 |
| njm | c8 | uniform50 | NJ* | +0.004 [-0.011, +0.019] (n=29) | 8 |
| njm | c8 | uniform50 | BioNJ* | -0.000 [-0.021, +0.020] (n=25) | 13 |
| njm | c8 | uniform50 | MVR* | +0.017 [-0.004, +0.035] (n=26) | 12 |
| njm | c8 | uniform50 | Calibrated ASTRID-2 (Python) | +0.018 [+0.008, +0.028] (n=40) | 0 |
| nute | c2 | between25 | NJ* | -0.011 [-0.023, -0.000] (n=80) | 0 |
| nute | c2 | between25 | BioNJ* | -0.015 [-0.028, -0.003] (n=80) | 0 |
| nute | c2 | between25 | MVR* | -0.010 [-0.019, -0.001] (n=80) | 0 |
| nute | c2 | between25 | Calibrated ASTRID-2 (Python) | -0.006 [-0.020, +0.007] (n=80) | 0 |
| nute | c2 | between50 | NJ* | -0.015 [-0.029, -0.002] (n=80) | 0 |
| nute | c2 | between50 | BioNJ* | -0.019 [-0.034, -0.003] (n=80) | 0 |
| nute | c2 | between50 | MVR* | -0.001 [-0.012, +0.010] (n=80) | 0 |
| nute | c2 | between50 | Calibrated ASTRID-2 (Python) | -0.013 [-0.031, +0.005] (n=80) | 0 |
| nute | c2 | uniform25 | NJ* | -0.006 [-0.018, +0.006] (n=80) | 0 |
| nute | c2 | uniform25 | BioNJ* | -0.004 [-0.014, +0.005] (n=80) | 0 |
| nute | c2 | uniform25 | MVR* | -0.003 [-0.009, +0.003] (n=80) | 0 |
| nute | c2 | uniform25 | Calibrated ASTRID-2 (Python) | +0.010 [+0.000, +0.020] (n=80) | 0 |
| nute | c2 | uniform50 | NJ* | +0.005 [-0.007, +0.017] (n=80) | 0 |
| nute | c2 | uniform50 | BioNJ* | -0.001 [-0.013, +0.011] (n=80) | 0 |
| nute | c2 | uniform50 | MVR* | +0.009 [+0.001, +0.017] (n=80) | 0 |
| nute | c2 | uniform50 | Calibrated ASTRID-2 (Python) | +0.027 [+0.014, +0.041] (n=80) | 0 |
| onekp | c2 | between25 | NJ* | +0.007 [-0.007, +0.021] (n=10) | 0 |
| onekp | c2 | between25 | BioNJ* | -0.005 [-0.018, +0.007] (n=10) | 0 |
| onekp | c2 | between25 | MVR* | -0.002 [-0.019, +0.014] (n=10) | 0 |
| onekp | c2 | between25 | Calibrated ASTRID-2 (Python) | -0.004 [-0.018, +0.006] (n=10) | 0 |
| onekp | c2 | between50 | NJ* | -0.003 [-0.024, +0.018] (n=10) | 0 |
| onekp | c2 | between50 | BioNJ* | -0.016 [-0.031, -0.001] (n=10) | 0 |
| onekp | c2 | between50 | MVR* | -0.011 [-0.024, +0.003] (n=10) | 0 |
| onekp | c2 | between50 | Calibrated ASTRID-2 (Python) | +0.017 [+0.001, +0.034] (n=10) | 0 |
| onekp | c2 | uniform25 | NJ* | +0.007 [+0.000, +0.016] (n=10) | 0 |
| onekp | c2 | uniform25 | BioNJ* | +0.002 [-0.001, +0.006] (n=10) | 0 |
| onekp | c2 | uniform25 | MVR* | -0.003 [-0.009, +0.000] (n=10) | 0 |
| onekp | c2 | uniform25 | Calibrated ASTRID-2 (Python) | -0.002 [-0.006, +0.000] (n=10) | 0 |
| onekp | c2 | uniform50 | NJ* | +0.013 [-0.001, +0.032] (n=10) | 0 |
| onekp | c2 | uniform50 | BioNJ* | +0.003 [-0.009, +0.014] (n=10) | 0 |
| onekp | c2 | uniform50 | MVR* | +0.017 [+0.004, +0.031] (n=10) | 0 |
| onekp | c2 | uniform50 | Calibrated ASTRID-2 (Python) | +0.003 [-0.004, +0.012] (n=10) | 0 |
| onekp | c4 | between25 | NJ* | -0.007 [-0.024, +0.009] (n=8) | 2 |
| onekp | c4 | between25 | BioNJ* | +0.037 [-0.010, +0.090] (n=9) | 1 |
| onekp | c4 | between25 | MVR* | +0.029 [+0.004, +0.058] (n=9) | 1 |
| onekp | c4 | between25 | Calibrated ASTRID-2 (Python) | -0.031 [-0.090, +0.012] (n=10) | 0 |
| onekp | c4 | between50 | NJ* | -0.024 [-0.130, +0.086] (n=6) | 4 |
| onekp | c4 | between50 | BioNJ* | -0.014 [-0.085, +0.071] (n=5) | 5 |
| onekp | c4 | between50 | MVR* | -0.029 [-0.089, +0.027] (n=6) | 4 |
| onekp | c4 | between50 | Calibrated ASTRID-2 (Python) | -0.018 [-0.079, +0.029] (n=10) | 0 |
| onekp | c4 | uniform25 | NJ* | -0.007 [-0.029, +0.009] (n=10) | 0 |
| onekp | c4 | uniform25 | BioNJ* | +0.016 [-0.003, +0.042] (n=9) | 1 |
| onekp | c4 | uniform25 | MVR* | -0.007 [-0.022, +0.003] (n=10) | 0 |
| onekp | c4 | uniform25 | Calibrated ASTRID-2 (Python) | +0.005 [-0.000, +0.013] (n=10) | 0 |
| onekp | c4 | uniform50 | NJ* | -0.006 [-0.028, +0.010] (n=10) | 0 |
| onekp | c4 | uniform50 | BioNJ* | -0.015 [-0.047, +0.020] (n=10) | 0 |
| onekp | c4 | uniform50 | MVR* | +0.008 [-0.014, +0.033] (n=10) | 0 |
| onekp | c4 | uniform50 | Calibrated ASTRID-2 (Python) | -0.034 [-0.093, +0.016] (n=10) | 0 |
| onekp | c8 | between25 | NJ* | -0.013 [-0.043, +0.017] (n=3) | 4 |
| onekp | c8 | between25 | BioNJ* | +0.035 [+0.016, +0.063] (n=4) | 3 |
| onekp | c8 | between25 | MVR* | +0.015 [-0.017, +0.055] (n=4) | 2 |
| onekp | c8 | between25 | Calibrated ASTRID-2 (Python) | -0.014 [-0.034, +0.004] (n=10) | 0 |
| onekp | c8 | between50 | NJ* | - | 7 |
| onekp | c8 | between50 | BioNJ* | +0.040 [-0.004, +0.078] (n=3) | 5 |
| onekp | c8 | between50 | MVR* | - | 7 |
| onekp | c8 | between50 | Calibrated ASTRID-2 (Python) | -0.018 [-0.055, +0.015] (n=10) | 0 |
| onekp | c8 | uniform25 | NJ* | -0.003 [-0.032, +0.022] (n=3) | 4 |
| onekp | c8 | uniform25 | BioNJ* | +0.007 [-0.009, +0.023] (n=4) | 4 |
| onekp | c8 | uniform25 | MVR* | -0.018 [-0.072, +0.037] (n=4) | 5 |
| onekp | c8 | uniform25 | Calibrated ASTRID-2 (Python) | -0.009 [-0.025, +0.011] (n=10) | 0 |
| onekp | c8 | uniform50 | NJ* | - | 5 |
| onekp | c8 | uniform50 | BioNJ* | +0.028 [-0.011, +0.087] (n=5) | 2 |
| onekp | c8 | uniform50 | MVR* | -0.023 [-0.114, +0.094] (n=4) | 3 |
| onekp | c8 | uniform50 | Calibrated ASTRID-2 (Python) | -0.002 [-0.035, +0.036] (n=10) | 0 |

### Between-group minus uniform mask, same number of masked entries

| Dataset | Cond | Level | Method | Mean diff [95% CI] |
|---|---|---|---|---|
| njm | c2 | 25% | NJ* | +0.001 [-0.016, +0.016] (n=40) |
| njm | c2 | 25% | BioNJ* | -0.003 [-0.019, +0.016] (n=40) |
| njm | c2 | 25% | MVR* | -0.000 [-0.011, +0.010] (n=40) |
| njm | c2 | 25% | Calibrated ASTRID-2 (Python) | +0.013 [-0.004, +0.035] (n=40) |
| njm | c2 | 50% | NJ* | -0.008 [-0.024, +0.005] (n=40) |
| njm | c2 | 50% | BioNJ* | +0.000 [-0.016, +0.015] (n=40) |
| njm | c2 | 50% | MVR* | -0.006 [-0.018, +0.004] (n=40) |
| njm | c2 | 50% | Calibrated ASTRID-2 (Python) | -0.003 [-0.021, +0.016] (n=40) |
| njm | c4 | 25% | NJ* | -0.006 [-0.017, +0.007] (n=40) |
| njm | c4 | 25% | BioNJ* | +0.013 [+0.004, +0.023] (n=39) |
| njm | c4 | 25% | MVR* | +0.001 [-0.008, +0.011] (n=40) |
| njm | c4 | 25% | Calibrated ASTRID-2 (Python) | -0.003 [-0.018, +0.010] (n=40) |
| njm | c4 | 50% | NJ* | +0.003 [-0.010, +0.018] (n=35) |
| njm | c4 | 50% | BioNJ* | +0.005 [-0.009, +0.020] (n=35) |
| njm | c4 | 50% | MVR* | -0.004 [-0.017, +0.008] (n=39) |
| njm | c4 | 50% | Calibrated ASTRID-2 (Python) | -0.017 [-0.031, -0.003] (n=40) |
| njm | c8 | 25% | NJ* | -0.021 [-0.041, -0.003] (n=25) |
| njm | c8 | 25% | BioNJ* | -0.006 [-0.026, +0.017] (n=25) |
| njm | c8 | 25% | MVR* | +0.006 [-0.017, +0.033] (n=23) |
| njm | c8 | 25% | Calibrated ASTRID-2 (Python) | +0.010 [-0.003, +0.025] (n=40) |
| njm | c8 | 50% | NJ* | +0.035 [+0.016, +0.054] (n=28) |
| njm | c8 | 50% | BioNJ* | +0.048 [+0.020, +0.075] (n=21) |
| njm | c8 | 50% | MVR* | +0.016 [-0.011, +0.042] (n=22) |
| njm | c8 | 50% | Calibrated ASTRID-2 (Python) | +0.001 [-0.011, +0.013] (n=40) |
| nute | c2 | 25% | NJ* | -0.005 [-0.015, +0.006] (n=80) |
| nute | c2 | 25% | BioNJ* | -0.011 [-0.023, +0.000] (n=80) |
| nute | c2 | 25% | MVR* | -0.007 [-0.017, +0.003] (n=80) |
| nute | c2 | 25% | Calibrated ASTRID-2 (Python) | -0.017 [-0.029, -0.004] (n=80) |
| nute | c2 | 50% | NJ* | -0.021 [-0.034, -0.006] (n=80) |
| nute | c2 | 50% | BioNJ* | -0.018 [-0.034, -0.002] (n=80) |
| nute | c2 | 50% | MVR* | -0.010 [-0.023, +0.002] (n=80) |
| nute | c2 | 50% | Calibrated ASTRID-2 (Python) | -0.040 [-0.058, -0.022] (n=80) |
| onekp | c2 | 25% | NJ* | -0.000 [-0.015, +0.015] (n=10) |
| onekp | c2 | 25% | BioNJ* | -0.007 [-0.019, +0.004] (n=10) |
| onekp | c2 | 25% | MVR* | +0.000 [-0.014, +0.016] (n=10) |
| onekp | c2 | 25% | Calibrated ASTRID-2 (Python) | -0.002 [-0.016, +0.008] (n=10) |
| onekp | c2 | 50% | NJ* | -0.016 [-0.041, +0.009] (n=10) |
| onekp | c2 | 50% | BioNJ* | -0.019 [-0.034, -0.003] (n=10) |
| onekp | c2 | 50% | MVR* | -0.027 [-0.047, -0.010] (n=10) |
| onekp | c2 | 50% | Calibrated ASTRID-2 (Python) | +0.014 [-0.000, +0.030] (n=10) |
| onekp | c4 | 25% | NJ* | +0.002 [-0.030, +0.037] (n=8) |
| onekp | c4 | 25% | BioNJ* | +0.026 [-0.035, +0.090] (n=8) |
| onekp | c4 | 25% | MVR* | +0.030 [+0.007, +0.059] (n=9) |
| onekp | c4 | 25% | Calibrated ASTRID-2 (Python) | -0.036 [-0.097, +0.008] (n=10) |
| onekp | c4 | 50% | NJ* | -0.024 [-0.125, +0.083] (n=6) |
| onekp | c4 | 50% | BioNJ* | -0.020 [-0.109, +0.080] (n=5) |
| onekp | c4 | 50% | MVR* | -0.027 [-0.084, +0.028] (n=6) |
| onekp | c4 | 50% | Calibrated ASTRID-2 (Python) | +0.016 [-0.017, +0.057] (n=10) |
| onekp | c8 | 25% | NJ* | +0.018 [-0.065, +0.100] (n=3) |
| onekp | c8 | 25% | BioNJ* | +0.023 [+0.014, +0.042] (n=3) |
| onekp | c8 | 25% | MVR* | +0.050 [-0.025, +0.123] (n=4) |
| onekp | c8 | 25% | Calibrated ASTRID-2 (Python) | -0.005 [-0.042, +0.022] (n=10) |
| onekp | c8 | 50% | NJ* | - |
| onekp | c8 | 50% | BioNJ* | +0.039 [+0.014, +0.068] (n=4) |
| onekp | c8 | 50% | MVR* | - |
| onekp | c8 | 50% | Calibrated ASTRID-2 (Python) | -0.015 [-0.044, +0.012] (n=10) |

## H1b: averaging bias


### Change in the ASTRID gap (ASTRID = fixed ASTRID-2, equal to ASTRID on complete matrices)

| Dataset | Gap | Contrast | Mean diff [95% CI] |
|---|---|---|---|
| njm | ASTRID − Asteroid | c2 − full | +0.097 [+0.060, +0.132] (n=40) |
| njm | ASTRID − Asteroid | c2 − u2 | +0.087 [+0.050, +0.123] (n=40) |
| njm | ASTRID − Asteroid | c4 − full | +0.014 [-0.022, +0.046] (n=40) |
| njm | ASTRID − Asteroid | c8 − full | -0.124 [-0.151, -0.101] (n=40) |
| njm | ASTRID − Asteroid | u2 − full | +0.010 [+0.001, +0.019] (n=40) |
| nute | ASTRID − Asteroid | c2 − full | +0.150 [+0.124, +0.176] (n=80) |
| nute | ASTRID − Asteroid | c2 − u2 | +0.141 [+0.115, +0.168] (n=80) |
| nute | ASTRID − Asteroid | c4 − full | - |
| nute | ASTRID − Asteroid | c8 − full | - |
| nute | ASTRID − Asteroid | u2 − full | +0.009 [-0.004, +0.023] (n=80) |
| njm | ASTRID − ASTRAL-III | c2 − full | +0.148 [+0.110, +0.187] (n=40) |
| njm | ASTRID − ASTRAL-III | c2 − u2 | +0.156 [+0.118, +0.194] (n=40) |
| njm | ASTRID − ASTRAL-III | c4 − full | +0.229 [+0.185, +0.268] (n=40) |
| njm | ASTRID − ASTRAL-III | c8 − full | +0.167 [+0.138, +0.195] (n=40) |
| njm | ASTRID − ASTRAL-III | u2 − full | -0.008 [-0.023, +0.006] (n=40) |
| nute | ASTRID − ASTRAL-III | c2 − full | +0.145 [+0.120, +0.168] (n=80) |
| nute | ASTRID − ASTRAL-III | c2 − u2 | +0.142 [+0.114, +0.167] (n=80) |
| nute | ASTRID − ASTRAL-III | c4 − full | - |
| nute | ASTRID − ASTRAL-III | c8 − full | - |
| nute | ASTRID − ASTRAL-III | u2 − full | +0.003 [-0.010, +0.016] (n=80) |

### Pruned minus counterfactual matrix (same missing entries and contributing genes)

| Dataset | Cond | Method | Mean diff [95% CI] |
|---|---|---|---|
| njm | c2 | NJ* | +0.201 [+0.166, +0.236] (n=40) |
| njm | c2 | BioNJ* | +0.211 [+0.179, +0.244] (n=40) |
| njm | c2 | MVR* | +0.193 [+0.162, +0.223] (n=40) |
| njm | c2 | Calibrated fill-in | +0.033 [+0.015, +0.054] (n=40) |
| njm | c4 | NJ* | +0.221 [+0.181, +0.265] (n=33) |
| njm | c4 | BioNJ* | +0.228 [+0.183, +0.273] (n=31) |
| njm | c4 | MVR* | +0.227 [+0.188, +0.266] (n=31) |
| njm | c4 | Calibrated fill-in | +0.066 [+0.048, +0.085] (n=40) |
| njm | c8 | NJ* | +0.123 [+0.073, +0.174] (n=21) |
| njm | c8 | BioNJ* | +0.155 [+0.124, +0.186] (n=20) |
| njm | c8 | MVR* | +0.213 [+0.183, +0.245] (n=19) |
| njm | c8 | Calibrated fill-in | +0.058 [+0.044, +0.075] (n=40) |
| nute | c2 | NJ* | +0.197 [+0.175, +0.219] (n=80) |
| nute | c2 | BioNJ* | +0.213 [+0.193, +0.235] (n=80) |
| nute | c2 | MVR* | +0.187 [+0.170, +0.207] (n=80) |
| nute | c2 | Calibrated fill-in | +0.100 [+0.082, +0.117] (n=80) |
| onekp | c2 | NJ* | +0.039 [+0.008, +0.068] (n=10) |
| onekp | c2 | BioNJ* | +0.084 [+0.048, +0.126] (n=10) |
| onekp | c2 | MVR* | +0.036 [-0.001, +0.060] (n=10) |
| onekp | c2 | Calibrated fill-in | +0.005 [-0.011, +0.018] (n=10) |
| onekp | c4 | NJ* | - |
| onekp | c4 | BioNJ* | - |
| onekp | c4 | MVR* | - |
| onekp | c4 | Calibrated fill-in | +0.040 [+0.007, +0.096] (n=10) |
| onekp | c8 | NJ* | - |
| onekp | c8 | BioNJ* | - |
| onekp | c8 | MVR* | - |
| onekp | c8 | Calibrated fill-in | +0.062 [+0.031, +0.090] (n=10) |

## H2: calibrated fill-in


### Paired differences on study-combination data

| Comparison | Subset | Mean diff [95% CI] |
|---|---|---|
| Calibrated fill-in − ASTRID-2 fixed | all | -0.015 [-0.022, -0.008] (n=230) |
| Calibrated fill-in − ASTRID-2 fixed | njm | -0.013 [-0.023, -0.004] (n=120) |
| Calibrated fill-in − ASTRID-2 fixed | nute | -0.017 [-0.029, -0.005] (n=80) |
| Calibrated fill-in − ASTRID-2 fixed | onekp | -0.016 [-0.026, -0.007] (n=30) |
| Calibrated fill-in − ASTRID-2 fixed | njm c2 | -0.033 [-0.055, -0.016] (n=40) |
| Calibrated fill-in − ASTRID-2 fixed | njm c4 | -0.018 [-0.037, -0.001] (n=40) |
| Calibrated fill-in − ASTRID-2 fixed | njm c8 | +0.013 [+0.005, +0.021] (n=40) |
| Calibrated fill-in − ASTRID-2 fixed | nute c2 | -0.017 [-0.029, -0.005] (n=80) |
| Calibrated fill-in − ASTRID-2 fixed | onekp c2 | -0.015 [-0.029, -0.004] (n=10) |
| Calibrated fill-in − ASTRID-2 fixed | onekp c4 | -0.014 [-0.035, +0.005] (n=10) |
| Calibrated fill-in − ASTRID-2 fixed | onekp c8 | -0.019 [-0.035, -0.006] (n=10) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | all | +0.015 [+0.005, +0.026] (n=230) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | njm | +0.024 [+0.007, +0.041] (n=120) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | nute | +0.010 [-0.004, +0.023] (n=80) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | onekp | -0.006 [-0.030, +0.020] (n=30) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | njm c2 | -0.048 [-0.068, -0.030] (n=40) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | njm c4 | +0.026 [-0.002, +0.057] (n=40) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | njm c8 | +0.094 [+0.077, +0.111] (n=40) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | nute c2 | +0.010 [-0.004, +0.023] (n=80) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | onekp c2 | +0.001 [-0.041, +0.063] (n=10) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | onekp c4 | -0.021 [-0.064, +0.014] (n=10) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | onekp c8 | +0.002 [-0.028, +0.038] (n=10) |
| Calibrated fill-in − NJ* | all | -0.030 [-0.042, -0.018] (n=214) |
| Calibrated fill-in − NJ* | njm | -0.027 [-0.044, -0.010] (n=110) |
| Calibrated fill-in − NJ* | nute | -0.038 [-0.056, -0.020] (n=80) |
| Calibrated fill-in − NJ* | onekp | -0.016 [-0.051, +0.018] (n=24) |
| Calibrated fill-in − NJ* | njm c2 | -0.043 [-0.076, -0.011] (n=40) |
| Calibrated fill-in − NJ* | njm c4 | -0.018 [-0.042, +0.005] (n=40) |
| Calibrated fill-in − NJ* | njm c8 | -0.016 [-0.049, +0.015] (n=30) |
| Calibrated fill-in − NJ* | nute c2 | -0.038 [-0.056, -0.020] (n=80) |
| Calibrated fill-in − NJ* | onekp c2 | -0.017 [-0.042, +0.013] (n=10) |
| Calibrated fill-in − NJ* | onekp c4 | -0.062 [-0.119, -0.007] (n=10) |
| Calibrated fill-in − NJ* | onekp c8 | +0.102 [+0.082, +0.128] (n=4) |
| Calibrated fill-in − BioNJ* | all | -0.033 [-0.045, -0.021] (n=212) |
| Calibrated fill-in − BioNJ* | njm | -0.026 [-0.044, -0.009] (n=107) |
| Calibrated fill-in − BioNJ* | nute | -0.046 [-0.066, -0.029] (n=80) |
| Calibrated fill-in − BioNJ* | onekp | -0.023 [-0.063, +0.017] (n=25) |
| Calibrated fill-in − BioNJ* | njm c2 | -0.043 [-0.077, -0.010] (n=40) |
| Calibrated fill-in − BioNJ* | njm c4 | -0.022 [-0.048, +0.003] (n=39) |
| Calibrated fill-in − BioNJ* | njm c8 | -0.007 [-0.037, +0.026] (n=28) |
| Calibrated fill-in − BioNJ* | nute c2 | -0.046 [-0.066, -0.029] (n=80) |
| Calibrated fill-in − BioNJ* | onekp c2 | -0.050 [-0.096, -0.005] (n=10) |
| Calibrated fill-in − BioNJ* | onekp c4 | -0.049 [-0.118, +0.018] (n=10) |
| Calibrated fill-in − BioNJ* | onekp c8 | +0.083 [+0.019, +0.122] (n=5) |
| Calibrated fill-in − MVR* | all | -0.016 [-0.027, -0.006] (n=214) |
| Calibrated fill-in − MVR* | njm | -0.017 [-0.033, -0.001] (n=109) |
| Calibrated fill-in − MVR* | nute | -0.021 [-0.037, -0.006] (n=80) |
| Calibrated fill-in − MVR* | onekp | +0.002 [-0.028, +0.031] (n=25) |
| Calibrated fill-in − MVR* | njm c2 | -0.014 [-0.045, +0.014] (n=40) |
| Calibrated fill-in − MVR* | njm c4 | -0.022 [-0.046, +0.002] (n=40) |
| Calibrated fill-in − MVR* | njm c8 | -0.013 [-0.041, +0.018] (n=29) |
| Calibrated fill-in − MVR* | nute c2 | -0.021 [-0.037, -0.006] (n=80) |
| Calibrated fill-in − MVR* | onekp c2 | -0.008 [-0.030, +0.014] (n=10) |
| Calibrated fill-in − MVR* | onekp c4 | -0.025 [-0.083, +0.029] (n=10) |
| Calibrated fill-in − MVR* | onekp c8 | +0.075 [+0.041, +0.111] (n=5) |

## H3: two-stage method


### Paired differences on study-combination data

| Comparison | Subset | Mean diff [95% CI] |
|---|---|---|
| Two-stage − Calibrated fill-in | all | -0.120 [-0.133, -0.107] (n=230) |
| Two-stage − Calibrated fill-in | njm | -0.124 [-0.141, -0.108] (n=120) |
| Two-stage − Calibrated fill-in | nute | -0.130 [-0.153, -0.107] (n=80) |
| Two-stage − Calibrated fill-in | onekp | -0.074 [-0.103, -0.048] (n=30) |
| Two-stage − Calibrated fill-in | njm c2 | -0.118 [-0.147, -0.086] (n=40) |
| Two-stage − Calibrated fill-in | njm c4 | -0.144 [-0.171, -0.118] (n=40) |
| Two-stage − Calibrated fill-in | njm c8 | -0.112 [-0.143, -0.082] (n=40) |
| Two-stage − Calibrated fill-in | nute c2 | -0.130 [-0.153, -0.107] (n=80) |
| Two-stage − Calibrated fill-in | onekp c2 | -0.038 [-0.062, -0.015] (n=10) |
| Two-stage − Calibrated fill-in | onekp c4 | -0.079 [-0.141, -0.027] (n=10) |
| Two-stage − Calibrated fill-in | onekp c8 | -0.105 [-0.152, -0.061] (n=10) |
| Two-stage − Asteroid | all | -0.082 [-0.099, -0.065] (n=230) |
| Two-stage − Asteroid | njm | -0.141 [-0.165, -0.116] (n=120) |
| Two-stage − Asteroid | nute | +0.005 [-0.005, +0.017] (n=80) |
| Two-stage − Asteroid | onekp | -0.075 [-0.108, -0.043] (n=30) |
| Two-stage − Asteroid | njm c2 | -0.053 [-0.087, -0.018] (n=40) |
| Two-stage − Asteroid | njm c4 | -0.148 [-0.187, -0.109] (n=40) |
| Two-stage − Asteroid | njm c8 | -0.223 [-0.258, -0.189] (n=40) |
| Two-stage − Asteroid | nute c2 | +0.005 [-0.005, +0.017] (n=80) |
| Two-stage − Asteroid | onekp c2 | -0.007 [-0.016, -0.000] (n=10) |
| Two-stage − Asteroid | onekp c4 | -0.080 [-0.139, -0.013] (n=10) |
| Two-stage − Asteroid | onekp c8 | -0.138 [-0.176, -0.092] (n=10) |
| Two-stage − NJ* | all | -0.152 [-0.167, -0.137] (n=214) |
| Two-stage − NJ* | njm | -0.154 [-0.177, -0.133] (n=110) |
| Two-stage − NJ* | nute | -0.168 [-0.189, -0.147] (n=80) |
| Two-stage − NJ* | onekp | -0.090 [-0.128, -0.055] (n=24) |
| Two-stage − NJ* | njm c2 | -0.161 [-0.199, -0.120] (n=40) |
| Two-stage − NJ* | njm c4 | -0.162 [-0.199, -0.128] (n=40) |
| Two-stage − NJ* | njm c8 | -0.134 [-0.169, -0.100] (n=30) |
| Two-stage − NJ* | nute c2 | -0.168 [-0.189, -0.147] (n=80) |
| Two-stage − NJ* | onekp c2 | -0.055 [-0.081, -0.028] (n=10) |
| Two-stage − NJ* | onekp c4 | -0.140 [-0.208, -0.077] (n=10) |
| Two-stage − NJ* | onekp c8 | -0.053 [-0.137, +0.050] (n=4) |
| Two-stage − BioNJ* | all | -0.155 [-0.169, -0.140] (n=212) |
| Two-stage − BioNJ* | njm | -0.153 [-0.175, -0.132] (n=107) |
| Two-stage − BioNJ* | nute | -0.176 [-0.198, -0.154] (n=80) |
| Two-stage − BioNJ* | onekp | -0.095 [-0.135, -0.058] (n=25) |
| Two-stage − BioNJ* | njm c2 | -0.161 [-0.198, -0.122] (n=40) |
| Two-stage − BioNJ* | njm c4 | -0.168 [-0.208, -0.128] (n=39) |
| Two-stage − BioNJ* | njm c8 | -0.122 [-0.154, -0.090] (n=28) |
| Two-stage − BioNJ* | nute c2 | -0.176 [-0.198, -0.154] (n=80) |
| Two-stage − BioNJ* | onekp c2 | -0.088 [-0.130, -0.049] (n=10) |
| Two-stage − BioNJ* | onekp c4 | -0.128 [-0.195, -0.060] (n=10) |
| Two-stage − BioNJ* | onekp c8 | -0.044 [-0.108, +0.025] (n=5) |
| Two-stage − MVR* | all | -0.136 [-0.151, -0.121] (n=214) |
| Two-stage − MVR* | njm | -0.141 [-0.163, -0.119] (n=109) |
| Two-stage − MVR* | nute | -0.150 [-0.172, -0.130] (n=80) |
| Two-stage − MVR* | onekp | -0.071 [-0.105, -0.037] (n=25) |
| Two-stage − MVR* | njm c2 | -0.132 [-0.170, -0.092] (n=40) |
| Two-stage − MVR* | njm c4 | -0.166 [-0.203, -0.132] (n=40) |
| Two-stage − MVR* | njm c8 | -0.118 [-0.152, -0.085] (n=29) |
| Two-stage − MVR* | nute c2 | -0.150 [-0.172, -0.130] (n=80) |
| Two-stage − MVR* | onekp c2 | -0.046 [-0.060, -0.032] (n=10) |
| Two-stage − MVR* | onekp c4 | -0.103 [-0.159, -0.042] (n=10) |
| Two-stage − MVR* | onekp c8 | -0.058 [-0.171, +0.056] (n=5) |
| Two-stage − ASTRAL-III | all | +0.032 [+0.020, +0.045] (n=230) |
| Two-stage − ASTRAL-III | njm | +0.058 [+0.038, +0.077] (n=120) |
| Two-stage − ASTRAL-III | nute | +0.000 [-0.017, +0.016] (n=80) |
| Two-stage − ASTRAL-III | onekp | +0.015 [-0.014, +0.047] (n=30) |
| Two-stage − ASTRAL-III | njm c2 | +0.011 [-0.015, +0.042] (n=40) |
| Two-stage − ASTRAL-III | njm c4 | +0.080 [+0.038, +0.119] (n=40) |
| Two-stage − ASTRAL-III | njm c8 | +0.082 [+0.052, +0.110] (n=40) |
| Two-stage − ASTRAL-III | nute c2 | +0.000 [-0.017, +0.016] (n=80) |
| Two-stage − ASTRAL-III | onekp c2 | -0.013 [-0.024, -0.002] (n=10) |
| Two-stage − ASTRAL-III | onekp c4 | +0.050 [+0.015, +0.088] (n=10) |
| Two-stage − ASTRAL-III | onekp c8 | +0.008 [-0.066, +0.081] (n=10) |

### Main comparisons by ILS level

| Dataset | ILS | Comparison | Mean diff [95% CI] |
|---|---|---|---|
| njm | 10M | Calibrated fill-in − ASTRID-2 fixed | -0.009 [-0.023, +0.003] (n=60) |
| njm | 10M | Two-stage − Calibrated fill-in | -0.146 [-0.170, -0.123] (n=60) |
| njm | 10M | Two-stage − Asteroid | -0.189 [-0.225, -0.153] (n=60) |
| njm | 500K | Calibrated fill-in − ASTRID-2 fixed | -0.017 [-0.032, -0.004] (n=60) |
| njm | 500K | Two-stage − Calibrated fill-in | -0.102 [-0.128, -0.077] (n=60) |
| njm | 500K | Two-stage − Asteroid | -0.093 [-0.120, -0.067] (n=60) |
| nute | 2M | Calibrated fill-in − ASTRID-2 fixed | -0.022 [-0.037, -0.010] (n=40) |
| nute | 2M | Two-stage − Calibrated fill-in | -0.119 [-0.149, -0.088] (n=40) |
| nute | 2M | Two-stage − Asteroid | +0.001 [-0.011, +0.017] (n=40) |
| nute | 500K | Calibrated fill-in − ASTRID-2 fixed | -0.012 [-0.033, +0.010] (n=40) |
| nute | 500K | Two-stage − Calibrated fill-in | -0.140 [-0.174, -0.107] (n=40) |
| nute | 500K | Two-stage − Asteroid | +0.010 [-0.005, +0.029] (n=40) |

### Failures (no tree returned)

| Dataset | Cond | Runs | Failures |
|---|---|---|---|
| njm | c2 | 40 | none |
| njm | c4 | 40 | BioNJ* 1 |
| njm | c8 | 40 | BioNJ* 12, MVR* 11, NJ* 10 |
| njm | full | 40 | none |
| njm | u2 | 40 | none |
| nute | c2 | 80 | none |
| nute | full | 80 | none |
| nute | u2 | 80 | none |
| onekp | c2 | 10 | none |
| onekp | c4 | 10 | none |
| onekp | c8 | 10 | BioNJ* 5, MVR* 5, NJ* 6 |
| onekp | full | 1 | none |
| onekp | u2 | 10 | none |

### Recovered fraction of true within-group and between-group edges (u2 and full use the c = 2 groups)

| Dataset | Cond | Method | Within | Between |
|---|---|---|---|---|
| njm | c2 | ASTRAL-III | 0.862 | 0.375 |
| njm | c2 | Asteroid | 0.772 | 0.075 |
| njm | c2 | Two-stage | 0.859 | 0.350 |
| njm | c2 | Calibrated fill-in | 0.774 | 0.100 |
| njm | c2 | Calibrated ASTRID-2 (Python) | 0.798 | 0.150 |
| njm | c2 | ASTRID-2 fixed + calibrated | 0.791 | 0.200 |
| njm | c2 | ASTRID-2 fixed | 0.685 | 0.025 |
| njm | c2 | ASTRID-2 released | 0.009 | 0.250 |
| njm | c2 | BioNJ* | 0.743 | 0.000 |
| njm | c2 | NJ* | 0.742 | 0.000 |
| njm | c2 | MVR* | 0.737 | 0.000 |
| njm | c4 | ASTRAL-III | 0.821 | 0.288 |
| njm | c4 | Asteroid | 0.542 | 0.034 |
| njm | c4 | Two-stage | 0.800 | 0.226 |
| njm | c4 | Calibrated fill-in | 0.718 | 0.115 |
| njm | c4 | Calibrated ASTRID-2 (Python) | 0.710 | 0.082 |
| njm | c4 | ASTRID-2 fixed + calibrated | 0.694 | 0.058 |
| njm | c4 | ASTRID-2 fixed | 0.596 | 0.062 |
| njm | c4 | ASTRID-2 released | 0.030 | 0.255 |
| njm | c4 | BioNJ* | 0.720 | 0.000 |
| njm | c4 | NJ* | 0.718 | 0.000 |
| njm | c4 | MVR* | 0.713 | 0.000 |
| njm | c8 | ASTRAL-III | 0.773 | 0.266 |
| njm | c8 | Asteroid | 0.405 | 0.025 |
| njm | c8 | Two-stage | 0.774 | 0.273 |
| njm | c8 | Calibrated fill-in | 0.693 | 0.133 |
| njm | c8 | Calibrated ASTRID-2 (Python) | 0.679 | 0.067 |
| njm | c8 | ASTRID-2 fixed + calibrated | 0.646 | 0.044 |
| njm | c8 | ASTRID-2 fixed | 0.606 | 0.105 |
| njm | c8 | ASTRID-2 released | 0.045 | 0.184 |
| njm | c8 | BioNJ* | 0.570 | 0.008 |
| njm | c8 | NJ* | 0.593 | 0.014 |
| njm | c8 | MVR* | 0.573 | 0.023 |
| njm | full | ASTRAL-III | 0.932 | 0.900 |
| njm | full | Asteroid | 0.926 | 0.850 |
| njm | full | Two-stage | 0.927 | 0.850 |
| njm | full | Calibrated fill-in | 0.927 | 0.875 |
| njm | full | Calibrated ASTRID-2 (Python) | 0.927 | 0.875 |
| njm | full | ASTRID-2 fixed + calibrated | 0.927 | 0.850 |
| njm | full | ASTRID-2 fixed | 0.927 | 0.850 |
| njm | full | ASTRID-2 released | 0.927 | 0.850 |
| njm | full | BioNJ* | 0.922 | 0.900 |
| njm | full | NJ* | 0.921 | 0.900 |
| njm | full | MVR* | 0.922 | 0.875 |
| njm | u2 | ASTRAL-III | 0.874 | 0.850 |
| njm | u2 | Asteroid | 0.863 | 0.850 |
| njm | u2 | Two-stage | 0.862 | 0.825 |
| njm | u2 | Calibrated fill-in | 0.842 | 0.800 |
| njm | u2 | Calibrated ASTRID-2 (Python) | 0.842 | 0.800 |
| njm | u2 | ASTRID-2 fixed + calibrated | 0.841 | 0.800 |
| njm | u2 | ASTRID-2 fixed | 0.841 | 0.800 |
| njm | u2 | ASTRID-2 released | 0.841 | 0.800 |
| njm | u2 | BioNJ* | 0.845 | 0.775 |
| njm | u2 | NJ* | 0.845 | 0.775 |
| njm | u2 | MVR* | 0.849 | 0.850 |
| nute | c2 | ASTRAL-III | 0.783 | 0.487 |
| nute | c2 | Asteroid | 0.764 | 0.450 |
| nute | c2 | Two-stage | 0.776 | 0.450 |
| nute | c2 | Calibrated fill-in | 0.618 | 0.138 |
| nute | c2 | Calibrated ASTRID-2 (Python) | 0.638 | 0.212 |
| nute | c2 | ASTRID-2 fixed + calibrated | 0.595 | 0.100 |
| nute | c2 | ASTRID-2 fixed | 0.552 | 0.100 |
| nute | c2 | ASTRID-2 released | 0.053 | 0.175 |
| nute | c2 | BioNJ* | 0.547 | 0.000 |
| nute | c2 | NJ* | 0.545 | 0.000 |
| nute | c2 | MVR* | 0.549 | 0.000 |
| nute | full | ASTRAL-III | 0.887 | 0.875 |
| nute | full | Asteroid | 0.882 | 0.887 |
| nute | full | Two-stage | 0.882 | 0.887 |
| nute | full | Calibrated fill-in | 0.881 | 0.887 |
| nute | full | Calibrated ASTRID-2 (Python) | 0.881 | 0.887 |
| nute | full | ASTRID-2 fixed + calibrated | 0.880 | 0.887 |
| nute | full | ASTRID-2 fixed | 0.880 | 0.887 |
| nute | full | ASTRID-2 released | 0.880 | 0.887 |
| nute | full | BioNJ* | 0.886 | 0.900 |
| nute | full | NJ* | 0.886 | 0.887 |
| nute | full | MVR* | 0.886 | 0.887 |
| nute | u2 | ASTRAL-III | 0.790 | 0.738 |
| nute | u2 | Asteroid | 0.791 | 0.762 |
| nute | u2 | Two-stage | 0.791 | 0.738 |
| nute | u2 | Calibrated fill-in | 0.790 | 0.738 |
| nute | u2 | Calibrated ASTRID-2 (Python) | 0.790 | 0.738 |
| nute | u2 | ASTRID-2 fixed + calibrated | 0.790 | 0.713 |
| nute | u2 | ASTRID-2 fixed | 0.790 | 0.713 |
| nute | u2 | ASTRID-2 released | 0.790 | 0.713 |
| nute | u2 | BioNJ* | 0.781 | 0.762 |
| nute | u2 | NJ* | 0.784 | 0.750 |
| nute | u2 | MVR* | 0.782 | 0.750 |

### Median running time (s)

| Dataset | ASTRAL-III | Asteroid | Two-stage | Calibrated fill-in | Calibrated ASTRID-2 (Python) | ASTRID-2 fixed + calibrated | ASTRID-2 fixed | ASTRID-2 released | BioNJ* | NJ* | MVR* |
|---|---|---|---|---|---|---|---|---|---|---|---|
| njm | 5.0 | 6.8 | 0.3 | 0.5 | 1.1 | 0.6 | 0.5 | 0.5 | 0.0 | 0.0 | 0.0 |
| nute | 3.6 | 0.7 | 0.1 | 0.6 | 1.2 | 0.7 | 0.7 | 0.6 | 0.0 | 0.0 | 0.0 |
| onekp | 20.0 | 31.2 | 1.3 | 0.6 | 1.1 | 0.7 | 0.6 | 0.5 | 0.1 | 0.1 | 0.1 |

### Upham et al. (2019) nuclear loci: families recovered as monophyletic

| Order | Taxa | Missing | Method | Monophyletic |
|---|---|---|---|---|
| CARNIVORA | 204 | 0.15 | NJ* | 13/13 |
| CARNIVORA | 204 | 0.15 | BioNJ* | 13/13 |
| CARNIVORA | 204 | 0.15 | MVR* | 13/13 |
| CARNIVORA | 204 | 0.15 | ASTRID-2 released | 0/13 |
| CARNIVORA | 204 | 0.15 | ASTRID-2 fixed | 13/13 |
| CARNIVORA | 204 | 0.15 | ASTRID-2 fixed + calibrated | 13/13 |
| CARNIVORA | 204 | 0.15 | Calibrated ASTRID-2 (Python) | 13/13 |
| CARNIVORA | 204 | 0.15 | Calibrated fill-in | 13/13 |
| CARNIVORA | 204 | 0.15 | ASTRAL-III | 13/13 |
| CARNIVORA | 204 | 0.15 | Asteroid | 13/13 |
| CARNIVORA | 204 | 0.15 | Two-stage | 13/13 |
| CETARTIODACTYLA | 101 | 0.19 | NJ* | 14/16 |
| CETARTIODACTYLA | 101 | 0.19 | BioNJ* | 14/16 |
| CETARTIODACTYLA | 101 | 0.19 | MVR* | 15/16 |
| CETARTIODACTYLA | 101 | 0.19 | ASTRID-2 released | 0/16 |
| CETARTIODACTYLA | 101 | 0.19 | ASTRID-2 fixed | 13/16 |
| CETARTIODACTYLA | 101 | 0.19 | ASTRID-2 fixed + calibrated | 14/16 |
| CETARTIODACTYLA | 101 | 0.19 | Calibrated ASTRID-2 (Python) | 14/16 |
| CETARTIODACTYLA | 101 | 0.19 | Calibrated fill-in | 13/16 |
| CETARTIODACTYLA | 101 | 0.19 | ASTRAL-III | 15/16 |
| CETARTIODACTYLA | 101 | 0.19 | Asteroid | 13/16 |
| CETARTIODACTYLA | 101 | 0.19 | Two-stage | 15/16 |
| CHIROPTERA | 513 | 0.22 | NJ* | 10/14 |
| CHIROPTERA | 513 | 0.22 | BioNJ* | 9/14 |
| CHIROPTERA | 513 | 0.22 | MVR* | 10/14 |
| CHIROPTERA | 513 | 0.22 | ASTRID-2 released | 0/14 |
| CHIROPTERA | 513 | 0.22 | ASTRID-2 fixed | 9/14 |
| CHIROPTERA | 513 | 0.22 | ASTRID-2 fixed + calibrated | 10/14 |
| CHIROPTERA | 513 | 0.22 | Calibrated ASTRID-2 (Python) | 11/14 |
| CHIROPTERA | 513 | 0.22 | Calibrated fill-in | 11/14 |
| CHIROPTERA | 513 | 0.22 | ASTRAL-III | 11/14 |
| CHIROPTERA | 513 | 0.22 | Asteroid | 11/14 |
| CHIROPTERA | 513 | 0.22 | Two-stage | 11/14 |
| PRIMATES | 208 | 0.10 | NJ* | 12/15 |
| PRIMATES | 208 | 0.10 | BioNJ* | 10/15 |
| PRIMATES | 208 | 0.10 | MVR* | 12/15 |
| PRIMATES | 208 | 0.10 | ASTRID-2 released | 0/15 |
| PRIMATES | 208 | 0.10 | ASTRID-2 fixed | 10/15 |
| PRIMATES | 208 | 0.10 | ASTRID-2 fixed + calibrated | 10/15 |
| PRIMATES | 208 | 0.10 | Calibrated ASTRID-2 (Python) | 10/15 |
| PRIMATES | 208 | 0.10 | Calibrated fill-in | 10/15 |
| PRIMATES | 208 | 0.10 | ASTRAL-III | 11/15 |
| PRIMATES | 208 | 0.10 | Asteroid | 13/15 |
| PRIMATES | 208 | 0.10 | Two-stage | 12/15 |
