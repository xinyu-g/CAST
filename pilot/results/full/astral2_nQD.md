# Full experiments: nQD

100 runs (astral2-high: 50, astral2-low: 50); 0 excluded for too few groups.

### Mean error by dataset and condition (F = failures)

| Dataset | Cond | n | Missing | ASTRAL-III | Asteroid | Two-stage | Calibrated fill-in | Calibrated ASTRID-2 (Python) | ASTRID-2 fixed + calibrated | ASTRID-2 fixed | ASTRID-2 released | BioNJ* | NJ* | MVR* |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| astral2-high | c2 | 10 | 0.33 | 0.129 | 0.271 | 0.114 | 0.273 | 0.253 | 0.261 | 0.331 | 0.476 | 0.287 | 0.272 | 0.281 |
| astral2-high | c4 | 10 | 0.63 | 0.194 | 0.477 | 0.205 | 0.288 | 0.346 | 0.347 | 0.373 | 0.321 | 0.404 | 0.397 (1F) | 0.418 |
| astral2-high | c8 | 10 | 0.82 | 0.270 | 0.558 | 0.363 | 0.488 | 0.547 | 0.541 | 0.504 | 0.345 | 0.492 | 0.495 (1F) | 0.492 |
| astral2-high | full | 10 | 0.00 | 0.041 | 0.039 | 0.039 | 0.043 | 0.043 | 0.039 | 0.039 | 0.039 | 0.039 | 0.030 | 0.041 |
| astral2-high | u2 | 10 | 0.00 | 0.049 | 0.042 | 0.039 | 0.045 | 0.045 | 0.050 | 0.050 | 0.050 | 0.048 | 0.060 | 0.049 |
| astral2-low | c2 | 10 | 0.33 | 0.105 | 0.258 | 0.106 | 0.282 | 0.228 | 0.213 | 0.314 | 0.475 | 0.311 | 0.309 | 0.262 |
| astral2-low | c4 | 10 | 0.63 | 0.178 | 0.450 | 0.283 | 0.359 | 0.330 | 0.325 | 0.423 | 0.317 | 0.404 | 0.393 | 0.389 |
| astral2-low | c8 | 10 | 0.82 | 0.218 | 0.550 | 0.281 | 0.490 | 0.552 | 0.547 | 0.499 | 0.335 | 0.440 (1F) | 0.448 (1F) | 0.455 (1F) |
| astral2-low | full | 10 | 0.00 | 0.045 | 0.077 | 0.075 | 0.075 | 0.075 | 0.076 | 0.076 | 0.076 | 0.074 | 0.067 | 0.043 |
| astral2-low | u2 | 10 | 0.00 | 0.054 | 0.052 | 0.045 | 0.074 | 0.074 | 0.072 | 0.072 | 0.072 | 0.073 | 0.072 | 0.051 |

## H1a: matrix incompleteness


### Masked minus unmasked error

| Dataset | Cond | Mask | Method | Mean diff [95% CI] | Fails after mask |
|---|---|---|---|---|---|
| astral2-high | c2 | between25 | NJ* | +0.024 [-0.004, +0.049] (n=10) | 0 |
| astral2-high | c2 | between25 | BioNJ* | +0.014 [-0.007, +0.035] (n=10) | 0 |
| astral2-high | c2 | between25 | MVR* | -0.009 [-0.018, +0.000] (n=10) | 0 |
| astral2-high | c2 | between25 | Calibrated ASTRID-2 (Python) | +0.016 [-0.007, +0.047] (n=10) | 0 |
| astral2-high | c2 | between50 | NJ* | -0.014 [-0.034, +0.002] (n=10) | 0 |
| astral2-high | c2 | between50 | BioNJ* | -0.017 [-0.044, +0.005] (n=10) | 0 |
| astral2-high | c2 | between50 | MVR* | -0.012 [-0.024, +0.001] (n=10) | 0 |
| astral2-high | c2 | between50 | Calibrated ASTRID-2 (Python) | +0.016 [-0.019, +0.055] (n=10) | 0 |
| astral2-high | c2 | uniform25 | NJ* | -0.004 [-0.022, +0.009] (n=10) | 0 |
| astral2-high | c2 | uniform25 | BioNJ* | -0.005 [-0.028, +0.011] (n=10) | 0 |
| astral2-high | c2 | uniform25 | MVR* | -0.004 [-0.016, +0.008] (n=10) | 0 |
| astral2-high | c2 | uniform25 | Calibrated ASTRID-2 (Python) | +0.027 [+0.002, +0.067] (n=10) | 0 |
| astral2-high | c2 | uniform50 | NJ* | +0.011 [-0.002, +0.025] (n=10) | 0 |
| astral2-high | c2 | uniform50 | BioNJ* | -0.012 [-0.032, +0.005] (n=10) | 0 |
| astral2-high | c2 | uniform50 | MVR* | -0.010 [-0.020, -0.000] (n=10) | 0 |
| astral2-high | c2 | uniform50 | Calibrated ASTRID-2 (Python) | +0.023 [+0.005, +0.051] (n=10) | 0 |
| astral2-high | c4 | between25 | NJ* | -0.005 [-0.045, +0.028] (n=9) | 0 |
| astral2-high | c4 | between25 | BioNJ* | +0.001 [-0.030, +0.029] (n=8) | 2 |
| astral2-high | c4 | between25 | MVR* | -0.018 [-0.030, -0.008] (n=10) | 0 |
| astral2-high | c4 | between25 | Calibrated ASTRID-2 (Python) | -0.021 [-0.049, +0.009] (n=10) | 0 |
| astral2-high | c4 | between50 | NJ* | +0.019 [+0.001, +0.038] (n=8) | 1 |
| astral2-high | c4 | between50 | BioNJ* | +0.013 [-0.008, +0.032] (n=10) | 0 |
| astral2-high | c4 | between50 | MVR* | -0.020 [-0.036, -0.004] (n=10) | 0 |
| astral2-high | c4 | between50 | Calibrated ASTRID-2 (Python) | -0.015 [-0.046, +0.028] (n=10) | 0 |
| astral2-high | c4 | uniform25 | NJ* | +0.006 [-0.011, +0.024] (n=9) | 0 |
| astral2-high | c4 | uniform25 | BioNJ* | +0.010 [-0.003, +0.023] (n=9) | 1 |
| astral2-high | c4 | uniform25 | MVR* | -0.015 [-0.036, +0.008] (n=10) | 0 |
| astral2-high | c4 | uniform25 | Calibrated ASTRID-2 (Python) | +0.008 [-0.006, +0.031] (n=10) | 0 |
| astral2-high | c4 | uniform50 | NJ* | +0.012 [-0.007, +0.031] (n=9) | 0 |
| astral2-high | c4 | uniform50 | BioNJ* | +0.005 [-0.017, +0.025] (n=10) | 0 |
| astral2-high | c4 | uniform50 | MVR* | -0.020 [-0.037, -0.000] (n=10) | 0 |
| astral2-high | c4 | uniform50 | Calibrated ASTRID-2 (Python) | +0.001 [-0.012, +0.017] (n=10) | 0 |
| astral2-high | c8 | between25 | NJ* | -0.006 [-0.025, +0.012] (n=9) | 0 |
| astral2-high | c8 | between25 | BioNJ* | +0.009 [-0.008, +0.026] (n=9) | 1 |
| astral2-high | c8 | between25 | MVR* | +0.012 [-0.004, +0.029] (n=10) | 0 |
| astral2-high | c8 | between25 | Calibrated ASTRID-2 (Python) | -0.019 [-0.028, -0.010] (n=10) | 0 |
| astral2-high | c8 | between50 | NJ* | +0.023 [+0.009, +0.044] (n=9) | 0 |
| astral2-high | c8 | between50 | BioNJ* | +0.000 [-0.013, +0.013] (n=9) | 1 |
| astral2-high | c8 | between50 | MVR* | +0.028 [+0.004, +0.057] (n=10) | 0 |
| astral2-high | c8 | between50 | Calibrated ASTRID-2 (Python) | -0.005 [-0.016, +0.003] (n=10) | 0 |
| astral2-high | c8 | uniform25 | NJ* | -0.002 [-0.015, +0.010] (n=9) | 0 |
| astral2-high | c8 | uniform25 | BioNJ* | +0.016 [-0.001, +0.039] (n=9) | 1 |
| astral2-high | c8 | uniform25 | MVR* | +0.009 [-0.008, +0.029] (n=10) | 0 |
| astral2-high | c8 | uniform25 | Calibrated ASTRID-2 (Python) | -0.010 [-0.029, +0.006] (n=10) | 0 |
| astral2-high | c8 | uniform50 | NJ* | -0.011 [-0.029, +0.009] (n=9) | 0 |
| astral2-high | c8 | uniform50 | BioNJ* | +0.002 [-0.013, +0.021] (n=10) | 0 |
| astral2-high | c8 | uniform50 | MVR* | +0.007 [-0.007, +0.022] (n=10) | 0 |
| astral2-high | c8 | uniform50 | Calibrated ASTRID-2 (Python) | -0.011 [-0.023, +0.003] (n=10) | 0 |
| astral2-low | c2 | between25 | NJ* | -0.001 [-0.009, +0.006] (n=10) | 0 |
| astral2-low | c2 | between25 | BioNJ* | -0.005 [-0.034, +0.021] (n=10) | 0 |
| astral2-low | c2 | between25 | MVR* | -0.001 [-0.011, +0.006] (n=10) | 0 |
| astral2-low | c2 | between25 | Calibrated ASTRID-2 (Python) | +0.009 [-0.010, +0.029] (n=10) | 0 |
| astral2-low | c2 | between50 | NJ* | -0.025 [-0.061, +0.001] (n=10) | 0 |
| astral2-low | c2 | between50 | BioNJ* | -0.014 [-0.052, +0.022] (n=10) | 0 |
| astral2-low | c2 | between50 | MVR* | -0.016 [-0.035, +0.001] (n=10) | 0 |
| astral2-low | c2 | between50 | Calibrated ASTRID-2 (Python) | -0.038 [-0.058, -0.019] (n=10) | 0 |
| astral2-low | c2 | uniform25 | NJ* | -0.003 [-0.007, +0.000] (n=10) | 0 |
| astral2-low | c2 | uniform25 | BioNJ* | +0.004 [-0.003, +0.015] (n=10) | 0 |
| astral2-low | c2 | uniform25 | MVR* | -0.000 [-0.002, +0.001] (n=10) | 0 |
| astral2-low | c2 | uniform25 | Calibrated ASTRID-2 (Python) | +0.020 [+0.002, +0.044] (n=10) | 0 |
| astral2-low | c2 | uniform50 | NJ* | -0.011 [-0.027, -0.000] (n=10) | 0 |
| astral2-low | c2 | uniform50 | BioNJ* | +0.004 [-0.002, +0.011] (n=10) | 0 |
| astral2-low | c2 | uniform50 | MVR* | +0.002 [-0.002, +0.007] (n=10) | 0 |
| astral2-low | c2 | uniform50 | Calibrated ASTRID-2 (Python) | -0.004 [-0.030, +0.018] (n=10) | 0 |
| astral2-low | c4 | between25 | NJ* | -0.000 [-0.030, +0.036] (n=10) | 0 |
| astral2-low | c4 | between25 | BioNJ* | -0.009 [-0.024, +0.004] (n=10) | 0 |
| astral2-low | c4 | between25 | MVR* | +0.006 [-0.019, +0.032] (n=10) | 0 |
| astral2-low | c4 | between25 | Calibrated ASTRID-2 (Python) | +0.005 [-0.017, +0.026] (n=10) | 0 |
| astral2-low | c4 | between50 | NJ* | -0.010 [-0.037, +0.019] (n=10) | 0 |
| astral2-low | c4 | between50 | BioNJ* | -0.018 [-0.053, +0.007] (n=10) | 0 |
| astral2-low | c4 | between50 | MVR* | -0.019 [-0.063, +0.016] (n=10) | 0 |
| astral2-low | c4 | between50 | Calibrated ASTRID-2 (Python) | -0.022 [-0.051, +0.010] (n=10) | 0 |
| astral2-low | c4 | uniform25 | NJ* | +0.003 [-0.003, +0.009] (n=10) | 0 |
| astral2-low | c4 | uniform25 | BioNJ* | -0.001 [-0.008, +0.006] (n=10) | 0 |
| astral2-low | c4 | uniform25 | MVR* | -0.004 [-0.025, +0.009] (n=10) | 0 |
| astral2-low | c4 | uniform25 | Calibrated ASTRID-2 (Python) | -0.002 [-0.023, +0.021] (n=10) | 0 |
| astral2-low | c4 | uniform50 | NJ* | +0.006 [+0.000, +0.012] (n=10) | 0 |
| astral2-low | c4 | uniform50 | BioNJ* | -0.005 [-0.019, +0.008] (n=10) | 0 |
| astral2-low | c4 | uniform50 | MVR* | +0.018 [-0.001, +0.037] (n=10) | 0 |
| astral2-low | c4 | uniform50 | Calibrated ASTRID-2 (Python) | -0.009 [-0.041, +0.021] (n=10) | 0 |
| astral2-low | c8 | between25 | NJ* | +0.022 [+0.001, +0.043] (n=9) | 1 |
| astral2-low | c8 | between25 | BioNJ* | +0.021 [-0.002, +0.042] (n=8) | 2 |
| astral2-low | c8 | between25 | MVR* | +0.033 [+0.012, +0.057] (n=9) | 0 |
| astral2-low | c8 | between25 | Calibrated ASTRID-2 (Python) | -0.010 [-0.019, +0.001] (n=10) | 0 |
| astral2-low | c8 | between50 | NJ* | +0.029 [-0.005, +0.058] (n=8) | 1 |
| astral2-low | c8 | between50 | BioNJ* | +0.035 [+0.019, +0.051] (n=9) | 1 |
| astral2-low | c8 | between50 | MVR* | +0.044 [+0.020, +0.069] (n=8) | 1 |
| astral2-low | c8 | between50 | Calibrated ASTRID-2 (Python) | +0.002 [-0.017, +0.019] (n=10) | 0 |
| astral2-low | c8 | uniform25 | NJ* | -0.013 [-0.033, +0.005] (n=9) | 1 |
| astral2-low | c8 | uniform25 | BioNJ* | +0.000 [-0.028, +0.024] (n=9) | 1 |
| astral2-low | c8 | uniform25 | MVR* | +0.015 [-0.002, +0.034] (n=9) | 1 |
| astral2-low | c8 | uniform25 | Calibrated ASTRID-2 (Python) | -0.005 [-0.011, +0.001] (n=10) | 0 |
| astral2-low | c8 | uniform50 | NJ* | -0.009 [-0.040, +0.018] (n=9) | 0 |
| astral2-low | c8 | uniform50 | BioNJ* | -0.008 [-0.037, +0.018] (n=9) | 1 |
| astral2-low | c8 | uniform50 | MVR* | +0.025 [+0.013, +0.037] (n=9) | 0 |
| astral2-low | c8 | uniform50 | Calibrated ASTRID-2 (Python) | +0.001 [-0.007, +0.009] (n=10) | 0 |

### Between-group minus uniform mask, same number of masked entries

| Dataset | Cond | Level | Method | Mean diff [95% CI] |
|---|---|---|---|---|
| astral2-high | c2 | 25% | NJ* | +0.028 [-0.007, +0.064] (n=10) |
| astral2-high | c2 | 25% | BioNJ* | +0.019 [-0.000, +0.039] (n=10) |
| astral2-high | c2 | 25% | MVR* | -0.005 [-0.018, +0.007] (n=10) |
| astral2-high | c2 | 25% | Calibrated ASTRID-2 (Python) | -0.011 [-0.027, +0.003] (n=10) |
| astral2-high | c2 | 50% | NJ* | -0.025 [-0.053, -0.001] (n=10) |
| astral2-high | c2 | 50% | BioNJ* | -0.006 [-0.034, +0.019] (n=10) |
| astral2-high | c2 | 50% | MVR* | -0.002 [-0.016, +0.011] (n=10) |
| astral2-high | c2 | 50% | Calibrated ASTRID-2 (Python) | -0.007 [-0.037, +0.022] (n=10) |
| astral2-high | c4 | 25% | NJ* | -0.011 [-0.032, +0.007] (n=10) |
| astral2-high | c4 | 25% | BioNJ* | +0.008 [-0.010, +0.028] (n=7) |
| astral2-high | c4 | 25% | MVR* | -0.003 [-0.027, +0.019] (n=10) |
| astral2-high | c4 | 25% | Calibrated ASTRID-2 (Python) | -0.029 [-0.052, -0.004] (n=10) |
| astral2-high | c4 | 50% | NJ* | +0.012 [-0.015, +0.045] (n=9) |
| astral2-high | c4 | 50% | BioNJ* | +0.009 [-0.017, +0.034] (n=10) |
| astral2-high | c4 | 50% | MVR* | -0.001 [-0.016, +0.015] (n=10) |
| astral2-high | c4 | 50% | Calibrated ASTRID-2 (Python) | -0.016 [-0.042, +0.015] (n=10) |
| astral2-high | c8 | 25% | NJ* | -0.006 [-0.017, +0.005] (n=10) |
| astral2-high | c8 | 25% | BioNJ* | -0.006 [-0.027, +0.017] (n=8) |
| astral2-high | c8 | 25% | MVR* | +0.004 [-0.017, +0.027] (n=10) |
| astral2-high | c8 | 25% | Calibrated ASTRID-2 (Python) | -0.009 [-0.021, +0.007] (n=10) |
| astral2-high | c8 | 50% | NJ* | +0.032 [+0.021, +0.043] (n=10) |
| astral2-high | c8 | 50% | BioNJ* | +0.006 [-0.012, +0.021] (n=9) |
| astral2-high | c8 | 50% | MVR* | +0.021 [+0.007, +0.038] (n=10) |
| astral2-high | c8 | 50% | Calibrated ASTRID-2 (Python) | +0.005 [-0.007, +0.017] (n=10) |
| astral2-low | c2 | 25% | NJ* | +0.001 [-0.007, +0.009] (n=10) |
| astral2-low | c2 | 25% | BioNJ* | -0.009 [-0.037, +0.015] (n=10) |
| astral2-low | c2 | 25% | MVR* | -0.001 [-0.012, +0.007] (n=10) |
| astral2-low | c2 | 25% | Calibrated ASTRID-2 (Python) | -0.011 [-0.026, +0.006] (n=10) |
| astral2-low | c2 | 50% | NJ* | -0.014 [-0.055, +0.019] (n=10) |
| astral2-low | c2 | 50% | BioNJ* | -0.018 [-0.056, +0.017] (n=10) |
| astral2-low | c2 | 50% | MVR* | -0.018 [-0.035, -0.003] (n=10) |
| astral2-low | c2 | 50% | Calibrated ASTRID-2 (Python) | -0.034 [-0.062, -0.006] (n=10) |
| astral2-low | c4 | 25% | NJ* | -0.003 [-0.029, +0.028] (n=10) |
| astral2-low | c4 | 25% | BioNJ* | -0.008 [-0.026, +0.009] (n=10) |
| astral2-low | c4 | 25% | MVR* | +0.010 [-0.012, +0.029] (n=10) |
| astral2-low | c4 | 25% | Calibrated ASTRID-2 (Python) | +0.008 [-0.021, +0.035] (n=10) |
| astral2-low | c4 | 50% | NJ* | -0.016 [-0.041, +0.011] (n=10) |
| astral2-low | c4 | 50% | BioNJ* | -0.013 [-0.041, +0.009] (n=10) |
| astral2-low | c4 | 50% | MVR* | -0.037 [-0.075, -0.010] (n=10) |
| astral2-low | c4 | 50% | Calibrated ASTRID-2 (Python) | -0.014 [-0.059, +0.035] (n=10) |
| astral2-low | c8 | 25% | NJ* | +0.034 [+0.017, +0.050] (n=9) |
| astral2-low | c8 | 25% | BioNJ* | +0.014 [+0.001, +0.027] (n=8) |
| astral2-low | c8 | 25% | MVR* | +0.017 [+0.001, +0.034] (n=9) |
| astral2-low | c8 | 25% | Calibrated ASTRID-2 (Python) | -0.005 [-0.013, +0.004] (n=10) |
| astral2-low | c8 | 50% | NJ* | +0.029 [-0.009, +0.065] (n=9) |
| astral2-low | c8 | 50% | BioNJ* | +0.043 [+0.020, +0.069] (n=9) |
| astral2-low | c8 | 50% | MVR* | +0.016 [-0.005, +0.033] (n=9) |
| astral2-low | c8 | 50% | Calibrated ASTRID-2 (Python) | +0.002 [-0.018, +0.019] (n=10) |

## H1b: averaging bias


### Change in the ASTRID gap (ASTRID = fixed ASTRID-2, equal to ASTRID on complete matrices)

| Dataset | Gap | Contrast | Mean diff [95% CI] |
|---|---|---|---|
| astral2-high | ASTRID − Asteroid | c2 − full | +0.060 [+0.003, +0.119] (n=10) |
| astral2-high | ASTRID − Asteroid | c2 − u2 | +0.051 [-0.023, +0.128] (n=10) |
| astral2-high | ASTRID − Asteroid | c4 − full | -0.104 [-0.167, -0.035] (n=10) |
| astral2-high | ASTRID − Asteroid | c8 − full | -0.054 [-0.108, -0.011] (n=10) |
| astral2-high | ASTRID − Asteroid | u2 − full | +0.009 [-0.009, +0.032] (n=10) |
| astral2-low | ASTRID − Asteroid | c2 − full | +0.056 [-0.002, +0.107] (n=10) |
| astral2-low | ASTRID − Asteroid | c2 − u2 | +0.035 [-0.020, +0.080] (n=10) |
| astral2-low | ASTRID − Asteroid | c4 − full | -0.027 [-0.074, +0.017] (n=10) |
| astral2-low | ASTRID − Asteroid | c8 − full | -0.050 [-0.096, -0.003] (n=10) |
| astral2-low | ASTRID − Asteroid | u2 − full | +0.021 [-0.008, +0.055] (n=10) |
| astral2-high | ASTRID − ASTRAL-III | c2 − full | +0.204 [+0.141, +0.276] (n=10) |
| astral2-high | ASTRID − ASTRAL-III | c2 − u2 | +0.200 [+0.125, +0.285] (n=10) |
| astral2-high | ASTRID − ASTRAL-III | c4 − full | +0.181 [+0.071, +0.297] (n=10) |
| astral2-high | ASTRID − ASTRAL-III | c8 − full | +0.236 [+0.163, +0.306] (n=10) |
| astral2-high | ASTRID − ASTRAL-III | u2 − full | +0.004 [-0.019, +0.034] (n=10) |
| astral2-low | ASTRID − ASTRAL-III | c2 − full | +0.178 [+0.099, +0.257] (n=10) |
| astral2-low | ASTRID − ASTRAL-III | c2 − u2 | +0.190 [+0.112, +0.273] (n=10) |
| astral2-low | ASTRID − ASTRAL-III | c4 − full | +0.214 [+0.134, +0.302] (n=10) |
| astral2-low | ASTRID − ASTRAL-III | c8 − full | +0.250 [+0.182, +0.320] (n=10) |
| astral2-low | ASTRID − ASTRAL-III | u2 − full | -0.012 [-0.042, +0.011] (n=10) |

### Pruned minus counterfactual matrix (same missing entries and contributing genes)

| Dataset | Cond | Method | Mean diff [95% CI] |
|---|---|---|---|
| astral2-high | c2 | NJ* | +0.197 [+0.150, +0.242] (n=10) |
| astral2-high | c2 | BioNJ* | +0.220 [+0.177, +0.264] (n=10) |
| astral2-high | c2 | MVR* | +0.209 [+0.160, +0.256] (n=10) |
| astral2-high | c2 | Calibrated fill-in | -0.020 [-0.067, +0.013] (n=10) |
| astral2-high | c4 | NJ* | +0.211 [+0.121, +0.302] (n=8) |
| astral2-high | c4 | BioNJ* | +0.233 [+0.139, +0.315] (n=7) |
| astral2-high | c4 | MVR* | +0.213 [+0.130, +0.298] (n=8) |
| astral2-high | c4 | Calibrated fill-in | +0.003 [-0.043, +0.041] (n=10) |
| astral2-high | c8 | NJ* | +0.263 [+0.202, +0.319] (n=8) |
| astral2-high | c8 | BioNJ* | +0.275 [+0.200, +0.330] (n=9) |
| astral2-high | c8 | MVR* | +0.282 [+0.236, +0.333] (n=8) |
| astral2-high | c8 | Calibrated fill-in | +0.055 [+0.027, +0.085] (n=10) |
| astral2-low | c2 | NJ* | +0.234 [+0.171, +0.297] (n=10) |
| astral2-low | c2 | BioNJ* | +0.234 [+0.177, +0.288] (n=10) |
| astral2-low | c2 | MVR* | +0.198 [+0.132, +0.257] (n=10) |
| astral2-low | c2 | Calibrated fill-in | +0.013 [-0.000, +0.031] (n=10) |
| astral2-low | c4 | NJ* | +0.229 [+0.118, +0.340] (n=6) |
| astral2-low | c4 | BioNJ* | +0.235 [+0.138, +0.328] (n=6) |
| astral2-low | c4 | MVR* | +0.235 [+0.133, +0.334] (n=5) |
| astral2-low | c4 | Calibrated fill-in | +0.011 [-0.024, +0.043] (n=10) |
| astral2-low | c8 | NJ* | +0.298 [+0.275, +0.320] (n=3) |
| astral2-low | c8 | BioNJ* | +0.230 [+0.052, +0.368] (n=4) |
| astral2-low | c8 | MVR* | - |
| astral2-low | c8 | Calibrated fill-in | +0.024 [+0.013, +0.035] (n=10) |

## H2: calibrated fill-in


### Paired differences on study-combination data

| Comparison | Subset | Mean diff [95% CI] |
|---|---|---|
| Calibrated fill-in − ASTRID-2 fixed | all | -0.044 [-0.061, -0.029] (n=60) |
| Calibrated fill-in − ASTRID-2 fixed | astral2-high | -0.053 [-0.076, -0.031] (n=30) |
| Calibrated fill-in − ASTRID-2 fixed | astral2-low | -0.035 [-0.060, -0.016] (n=30) |
| Calibrated fill-in − ASTRID-2 fixed | astral2-high c2 | -0.058 [-0.097, -0.029] (n=10) |
| Calibrated fill-in − ASTRID-2 fixed | astral2-high c4 | -0.085 [-0.129, -0.044] (n=10) |
| Calibrated fill-in − ASTRID-2 fixed | astral2-high c8 | -0.016 [-0.033, +0.006] (n=10) |
| Calibrated fill-in − ASTRID-2 fixed | astral2-low c2 | -0.032 [-0.059, -0.009] (n=10) |
| Calibrated fill-in − ASTRID-2 fixed | astral2-low c4 | -0.064 [-0.128, -0.019] (n=10) |
| Calibrated fill-in − ASTRID-2 fixed | astral2-low c8 | -0.009 [-0.030, +0.007] (n=10) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | all | -0.035 [-0.061, -0.011] (n=60) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | astral2-high | -0.020 [-0.050, +0.009] (n=30) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | astral2-low | -0.050 [-0.090, -0.012] (n=30) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | astral2-high c2 | -0.070 [-0.105, -0.044] (n=10) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | astral2-high c4 | -0.026 [-0.089, +0.038] (n=10) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | astral2-high c8 | +0.037 [+0.009, +0.070] (n=10) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | astral2-low c2 | -0.101 [-0.161, -0.044] (n=10) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | astral2-low c4 | -0.098 [-0.159, -0.045] (n=10) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | astral2-low c8 | +0.048 [+0.014, +0.086] (n=10) |
| Calibrated fill-in − NJ* | all | -0.022 [-0.048, +0.002] (n=57) |
| Calibrated fill-in − NJ* | astral2-high | -0.038 [-0.071, -0.003] (n=28) |
| Calibrated fill-in − NJ* | astral2-low | -0.007 [-0.043, +0.026] (n=29) |
| Calibrated fill-in − NJ* | astral2-high c2 | +0.001 [-0.055, +0.064] (n=10) |
| Calibrated fill-in − NJ* | astral2-high c4 | -0.109 [-0.166, -0.061] (n=9) |
| Calibrated fill-in − NJ* | astral2-high c8 | -0.010 [-0.047, +0.025] (n=9) |
| Calibrated fill-in − NJ* | astral2-low c2 | -0.028 [-0.053, -0.003] (n=10) |
| Calibrated fill-in − NJ* | astral2-low c4 | -0.034 [-0.118, +0.036] (n=10) |
| Calibrated fill-in − NJ* | astral2-low c8 | +0.045 [-0.000, +0.091] (n=9) |
| Calibrated fill-in − BioNJ* | all | -0.027 [-0.054, -0.003] (n=59) |
| Calibrated fill-in − BioNJ* | astral2-high | -0.045 [-0.079, -0.011] (n=30) |
| Calibrated fill-in − BioNJ* | astral2-low | -0.009 [-0.044, +0.024] (n=29) |
| Calibrated fill-in − BioNJ* | astral2-high c2 | -0.014 [-0.063, +0.049] (n=10) |
| Calibrated fill-in − BioNJ* | astral2-high c4 | -0.116 [-0.168, -0.061] (n=10) |
| Calibrated fill-in − BioNJ* | astral2-high c8 | -0.004 [-0.044, +0.031] (n=10) |
| Calibrated fill-in − BioNJ* | astral2-low c2 | -0.029 [-0.067, +0.001] (n=10) |
| Calibrated fill-in − BioNJ* | astral2-low c4 | -0.045 [-0.120, +0.019] (n=10) |
| Calibrated fill-in − BioNJ* | astral2-low c8 | +0.053 [+0.014, +0.093] (n=9) |
| Calibrated fill-in − MVR* | all | -0.020 [-0.046, +0.004] (n=59) |
| Calibrated fill-in − MVR* | astral2-high | -0.047 [-0.084, -0.011] (n=30) |
| Calibrated fill-in − MVR* | astral2-low | +0.008 [-0.021, +0.034] (n=29) |
| Calibrated fill-in − MVR* | astral2-high c2 | -0.007 [-0.057, +0.052] (n=10) |
| Calibrated fill-in − MVR* | astral2-high c4 | -0.130 [-0.184, -0.075] (n=10) |
| Calibrated fill-in − MVR* | astral2-high c8 | -0.004 [-0.045, +0.031] (n=10) |
| Calibrated fill-in − MVR* | astral2-low c2 | +0.019 [-0.007, +0.043] (n=10) |
| Calibrated fill-in − MVR* | astral2-low c4 | -0.030 [-0.098, +0.022] (n=10) |
| Calibrated fill-in − MVR* | astral2-low c8 | +0.038 [+0.004, +0.072] (n=9) |

## H3: two-stage method


### Paired differences on study-combination data

| Comparison | Subset | Mean diff [95% CI] |
|---|---|---|
| Two-stage − Calibrated fill-in | all | -0.138 [-0.165, -0.109] (n=60) |
| Two-stage − Calibrated fill-in | astral2-high | -0.122 [-0.161, -0.084] (n=30) |
| Two-stage − Calibrated fill-in | astral2-low | -0.154 [-0.193, -0.115] (n=30) |
| Two-stage − Calibrated fill-in | astral2-high c2 | -0.160 [-0.221, -0.090] (n=10) |
| Two-stage − Calibrated fill-in | astral2-high c4 | -0.083 [-0.128, -0.031] (n=10) |
| Two-stage − Calibrated fill-in | astral2-high c8 | -0.125 [-0.193, -0.056] (n=10) |
| Two-stage − Calibrated fill-in | astral2-low c2 | -0.176 [-0.240, -0.119] (n=10) |
| Two-stage − Calibrated fill-in | astral2-low c4 | -0.076 [-0.131, -0.018] (n=10) |
| Two-stage − Calibrated fill-in | astral2-low c8 | -0.209 [-0.263, -0.156] (n=10) |
| Two-stage − Asteroid | all | -0.202 [-0.228, -0.175] (n=60) |
| Two-stage − Asteroid | astral2-high | -0.208 [-0.246, -0.172] (n=30) |
| Two-stage − Asteroid | astral2-low | -0.196 [-0.232, -0.160] (n=30) |
| Two-stage − Asteroid | astral2-high c2 | -0.158 [-0.209, -0.110] (n=10) |
| Two-stage − Asteroid | astral2-high c4 | -0.272 [-0.333, -0.221] (n=10) |
| Two-stage − Asteroid | astral2-high c8 | -0.195 [-0.261, -0.136] (n=10) |
| Two-stage − Asteroid | astral2-low c2 | -0.152 [-0.206, -0.095] (n=10) |
| Two-stage − Asteroid | astral2-low c4 | -0.168 [-0.196, -0.142] (n=10) |
| Two-stage − Asteroid | astral2-low c8 | -0.269 [-0.339, -0.200] (n=10) |
| Two-stage − NJ* | all | -0.160 [-0.189, -0.129] (n=57) |
| Two-stage − NJ* | astral2-high | -0.162 [-0.206, -0.117] (n=28) |
| Two-stage − NJ* | astral2-low | -0.157 [-0.199, -0.113] (n=29) |
| Two-stage − NJ* | astral2-high c2 | -0.158 [-0.218, -0.098] (n=10) |
| Two-stage − NJ* | astral2-high c4 | -0.213 [-0.282, -0.155] (n=9) |
| Two-stage − NJ* | astral2-high c8 | -0.115 [-0.213, -0.023] (n=9) |
| Two-stage − NJ* | astral2-low c2 | -0.203 [-0.273, -0.139] (n=10) |
| Two-stage − NJ* | astral2-low c4 | -0.110 [-0.171, -0.045] (n=10) |
| Two-stage − NJ* | astral2-low c8 | -0.158 [-0.242, -0.077] (n=9) |
| Two-stage − BioNJ* | all | -0.163 [-0.193, -0.133] (n=59) |
| Two-stage − BioNJ* | astral2-high | -0.167 [-0.209, -0.124] (n=30) |
| Two-stage − BioNJ* | astral2-low | -0.159 [-0.198, -0.118] (n=29) |
| Two-stage − BioNJ* | astral2-high c2 | -0.174 [-0.229, -0.116] (n=10) |
| Two-stage − BioNJ* | astral2-high c4 | -0.199 [-0.259, -0.147] (n=10) |
| Two-stage − BioNJ* | astral2-high c8 | -0.129 [-0.218, -0.040] (n=10) |
| Two-stage − BioNJ* | astral2-low c2 | -0.205 [-0.271, -0.140] (n=10) |
| Two-stage − BioNJ* | astral2-low c4 | -0.121 [-0.169, -0.068] (n=10) |
| Two-stage − BioNJ* | astral2-low c8 | -0.150 [-0.233, -0.069] (n=9) |
| Two-stage − MVR* | all | -0.156 [-0.186, -0.126] (n=59) |
| Two-stage − MVR* | astral2-high | -0.170 [-0.215, -0.122] (n=30) |
| Two-stage − MVR* | astral2-low | -0.142 [-0.180, -0.104] (n=29) |
| Two-stage − MVR* | astral2-high c2 | -0.167 [-0.233, -0.098] (n=10) |
| Two-stage − MVR* | astral2-high c4 | -0.213 [-0.280, -0.153] (n=10) |
| Two-stage − MVR* | astral2-high c8 | -0.129 [-0.222, -0.037] (n=10) |
| Two-stage − MVR* | astral2-low c2 | -0.157 [-0.223, -0.092] (n=10) |
| Two-stage − MVR* | astral2-low c4 | -0.106 [-0.142, -0.066] (n=10) |
| Two-stage − MVR* | astral2-low c8 | -0.165 [-0.241, -0.090] (n=9) |
| Two-stage − ASTRAL-III | all | +0.043 [+0.009, +0.075] (n=60) |
| Two-stage − ASTRAL-III | astral2-high | +0.030 [-0.022, +0.079] (n=30) |
| Two-stage − ASTRAL-III | astral2-low | +0.056 [+0.013, +0.101] (n=30) |
| Two-stage − ASTRAL-III | astral2-high c2 | -0.015 [-0.087, +0.059] (n=10) |
| Two-stage − ASTRAL-III | astral2-high c4 | +0.011 [-0.076, +0.098] (n=10) |
| Two-stage − ASTRAL-III | astral2-high c8 | +0.093 [+0.013, +0.177] (n=10) |
| Two-stage − ASTRAL-III | astral2-low c2 | +0.001 [-0.056, +0.062] (n=10) |
| Two-stage − ASTRAL-III | astral2-low c4 | +0.105 [+0.046, +0.159] (n=10) |
| Two-stage − ASTRAL-III | astral2-low c8 | +0.063 [-0.021, +0.156] (n=10) |

### Main comparisons by ILS level

| Dataset | ILS | Comparison | Mean diff [95% CI] |
|---|---|---|---|
| astral2-high | high | Calibrated fill-in − ASTRID-2 fixed | -0.053 [-0.076, -0.031] (n=30) |
| astral2-high | high | Two-stage − Calibrated fill-in | -0.122 [-0.161, -0.084] (n=30) |
| astral2-high | high | Two-stage − Asteroid | -0.208 [-0.246, -0.172] (n=30) |
| astral2-low | low | Calibrated fill-in − ASTRID-2 fixed | -0.035 [-0.060, -0.016] (n=30) |
| astral2-low | low | Two-stage − Calibrated fill-in | -0.154 [-0.193, -0.115] (n=30) |
| astral2-low | low | Two-stage − Asteroid | -0.196 [-0.232, -0.160] (n=30) |

### Failures (no tree returned)

| Dataset | Cond | Runs | Failures |
|---|---|---|---|
| astral2-high | c2 | 10 | none |
| astral2-high | c4 | 10 | NJ* 1 |
| astral2-high | c8 | 10 | NJ* 1 |
| astral2-high | full | 10 | none |
| astral2-high | u2 | 10 | none |
| astral2-low | c2 | 10 | none |
| astral2-low | c4 | 10 | none |
| astral2-low | c8 | 10 | BioNJ* 1, MVR* 1, NJ* 1 |
| astral2-low | full | 10 | none |
| astral2-low | u2 | 10 | none |

### Recovered fraction of true within-group and between-group edges (u2 and full use the c = 2 groups)

| Dataset | Cond | Method | Within | Between |
|---|---|---|---|---|
| astral2-high | c2 | ASTRAL-III | 0.879 | 0.600 |
| astral2-high | c2 | Asteroid | 0.734 | 0.000 |
| astral2-high | c2 | Two-stage | 0.859 | 0.500 |
| astral2-high | c2 | Calibrated fill-in | 0.813 | 0.400 |
| astral2-high | c2 | Calibrated ASTRID-2 (Python) | 0.822 | 0.400 |
| astral2-high | c2 | ASTRID-2 fixed + calibrated | 0.822 | 0.300 |
| astral2-high | c2 | ASTRID-2 fixed | 0.665 | 0.100 |
| astral2-high | c2 | ASTRID-2 released | 0.006 | 0.300 |
| astral2-high | c2 | BioNJ* | 0.786 | 0.000 |
| astral2-high | c2 | NJ* | 0.783 | 0.000 |
| astral2-high | c2 | MVR* | 0.781 | 0.000 |
| astral2-high | c4 | ASTRAL-III | 0.814 | 0.255 |
| astral2-high | c4 | Asteroid | 0.481 | 0.000 |
| astral2-high | c4 | Two-stage | 0.811 | 0.235 |
| astral2-high | c4 | Calibrated fill-in | 0.751 | 0.216 |
| astral2-high | c4 | Calibrated ASTRID-2 (Python) | 0.728 | 0.137 |
| astral2-high | c4 | ASTRID-2 fixed + calibrated | 0.737 | 0.216 |
| astral2-high | c4 | ASTRID-2 fixed | 0.593 | 0.020 |
| astral2-high | c4 | ASTRID-2 released | 0.017 | 0.137 |
| astral2-high | c4 | BioNJ* | 0.752 | 0.000 |
| astral2-high | c4 | NJ* | 0.798 | 0.000 |
| astral2-high | c4 | MVR* | 0.751 | 0.000 |
| astral2-high | c8 | ASTRAL-III | 0.771 | 0.316 |
| astral2-high | c8 | Asteroid | 0.355 | 0.008 |
| astral2-high | c8 | Two-stage | 0.745 | 0.203 |
| astral2-high | c8 | Calibrated fill-in | 0.670 | 0.143 |
| astral2-high | c8 | Calibrated ASTRID-2 (Python) | 0.632 | 0.120 |
| astral2-high | c8 | ASTRID-2 fixed + calibrated | 0.625 | 0.105 |
| astral2-high | c8 | ASTRID-2 fixed | 0.460 | 0.045 |
| astral2-high | c8 | ASTRID-2 released | 0.034 | 0.128 |
| astral2-high | c8 | BioNJ* | 0.666 | 0.000 |
| astral2-high | c8 | NJ* | 0.668 | 0.017 |
| astral2-high | c8 | MVR* | 0.670 | 0.008 |
| astral2-high | full | ASTRAL-III | 0.932 | 1.000 |
| astral2-high | full | Asteroid | 0.927 | 1.000 |
| astral2-high | full | Two-stage | 0.927 | 1.000 |
| astral2-high | full | Calibrated fill-in | 0.926 | 1.000 |
| astral2-high | full | Calibrated ASTRID-2 (Python) | 0.926 | 1.000 |
| astral2-high | full | ASTRID-2 fixed + calibrated | 0.927 | 1.000 |
| astral2-high | full | ASTRID-2 fixed | 0.927 | 1.000 |
| astral2-high | full | ASTRID-2 released | 0.927 | 1.000 |
| astral2-high | full | BioNJ* | 0.928 | 1.000 |
| astral2-high | full | NJ* | 0.927 | 0.900 |
| astral2-high | full | MVR* | 0.925 | 1.000 |
| astral2-high | u2 | ASTRAL-III | 0.860 | 0.700 |
| astral2-high | u2 | Asteroid | 0.855 | 0.900 |
| astral2-high | u2 | Two-stage | 0.854 | 0.900 |
| astral2-high | u2 | Calibrated fill-in | 0.840 | 0.800 |
| astral2-high | u2 | Calibrated ASTRID-2 (Python) | 0.840 | 0.800 |
| astral2-high | u2 | ASTRID-2 fixed + calibrated | 0.836 | 0.800 |
| astral2-high | u2 | ASTRID-2 fixed | 0.836 | 0.800 |
| astral2-high | u2 | ASTRID-2 released | 0.836 | 0.800 |
| astral2-high | u2 | BioNJ* | 0.843 | 0.900 |
| astral2-high | u2 | NJ* | 0.838 | 0.700 |
| astral2-high | u2 | MVR* | 0.846 | 0.900 |
| astral2-low | c2 | ASTRAL-III | 0.833 | 0.300 |
| astral2-low | c2 | Asteroid | 0.732 | 0.000 |
| astral2-low | c2 | Two-stage | 0.843 | 0.200 |
| astral2-low | c2 | Calibrated fill-in | 0.787 | 0.100 |
| astral2-low | c2 | Calibrated ASTRID-2 (Python) | 0.804 | 0.200 |
| astral2-low | c2 | ASTRID-2 fixed + calibrated | 0.809 | 0.200 |
| astral2-low | c2 | ASTRID-2 fixed | 0.711 | 0.000 |
| astral2-low | c2 | ASTRID-2 released | 0.006 | 0.100 |
| astral2-low | c2 | BioNJ* | 0.742 | 0.000 |
| astral2-low | c2 | NJ* | 0.741 | 0.000 |
| astral2-low | c2 | MVR* | 0.740 | 0.000 |
| astral2-low | c4 | ASTRAL-III | 0.834 | 0.189 |
| astral2-low | c4 | Asteroid | 0.570 | 0.019 |
| astral2-low | c4 | Two-stage | 0.824 | 0.170 |
| astral2-low | c4 | Calibrated fill-in | 0.789 | 0.170 |
| astral2-low | c4 | Calibrated ASTRID-2 (Python) | 0.791 | 0.189 |
| astral2-low | c4 | ASTRID-2 fixed + calibrated | 0.791 | 0.226 |
| astral2-low | c4 | ASTRID-2 fixed | 0.676 | 0.038 |
| astral2-low | c4 | ASTRID-2 released | 0.011 | 0.189 |
| astral2-low | c4 | BioNJ* | 0.756 | 0.000 |
| astral2-low | c4 | NJ* | 0.755 | 0.000 |
| astral2-low | c4 | MVR* | 0.756 | 0.000 |
| astral2-low | c8 | ASTRAL-III | 0.797 | 0.243 |
| astral2-low | c8 | Asteroid | 0.406 | 0.029 |
| astral2-low | c8 | Two-stage | 0.819 | 0.221 |
| astral2-low | c8 | Calibrated fill-in | 0.747 | 0.154 |
| astral2-low | c8 | Calibrated ASTRID-2 (Python) | 0.705 | 0.096 |
| astral2-low | c8 | ASTRID-2 fixed + calibrated | 0.709 | 0.103 |
| astral2-low | c8 | ASTRID-2 fixed | 0.670 | 0.081 |
| astral2-low | c8 | ASTRID-2 released | 0.032 | 0.096 |
| astral2-low | c8 | BioNJ* | 0.728 | 0.000 |
| astral2-low | c8 | NJ* | 0.728 | 0.000 |
| astral2-low | c8 | MVR* | 0.728 | 0.000 |
| astral2-low | full | ASTRAL-III | 0.860 | 0.800 |
| astral2-low | full | Asteroid | 0.854 | 0.800 |
| astral2-low | full | Two-stage | 0.851 | 0.800 |
| astral2-low | full | Calibrated fill-in | 0.851 | 0.800 |
| astral2-low | full | Calibrated ASTRID-2 (Python) | 0.851 | 0.800 |
| astral2-low | full | ASTRID-2 fixed + calibrated | 0.852 | 0.800 |
| astral2-low | full | ASTRID-2 fixed | 0.852 | 0.800 |
| astral2-low | full | ASTRID-2 released | 0.852 | 0.800 |
| astral2-low | full | BioNJ* | 0.811 | 0.800 |
| astral2-low | full | NJ* | 0.815 | 0.800 |
| astral2-low | full | MVR* | 0.810 | 0.800 |
| astral2-low | u2 | ASTRAL-III | 0.849 | 0.800 |
| astral2-low | u2 | Asteroid | 0.839 | 0.800 |
| astral2-low | u2 | Two-stage | 0.839 | 0.800 |
| astral2-low | u2 | Calibrated fill-in | 0.833 | 0.800 |
| astral2-low | u2 | Calibrated ASTRID-2 (Python) | 0.833 | 0.800 |
| astral2-low | u2 | ASTRID-2 fixed + calibrated | 0.835 | 0.800 |
| astral2-low | u2 | ASTRID-2 fixed | 0.835 | 0.800 |
| astral2-low | u2 | ASTRID-2 released | 0.835 | 0.800 |
| astral2-low | u2 | BioNJ* | 0.787 | 0.800 |
| astral2-low | u2 | NJ* | 0.791 | 0.800 |
| astral2-low | u2 | MVR* | 0.787 | 0.900 |

### Median running time (s)

| Dataset | ASTRAL-III | Asteroid | Two-stage | Calibrated fill-in | Calibrated ASTRID-2 (Python) | ASTRID-2 fixed + calibrated | ASTRID-2 fixed | ASTRID-2 released | BioNJ* | NJ* | MVR* |
|---|---|---|---|---|---|---|---|---|---|---|---|
| astral2-high | 325.7 | 157.3 | 3.8 | 0.9 | 1.3 | 0.8 | 0.8 | 1.0 | 0.2 | 0.2 | 0.2 |
| astral2-low | 146.8 | 157.4 | 4.2 | 0.9 | 1.2 | 0.8 | 0.8 | 0.9 | 0.3 | 0.3 | 0.3 |
