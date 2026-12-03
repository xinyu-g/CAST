# Full experiments: nRF

100 runs (astral2-high: 50, astral2-low: 50); 0 excluded for too few groups.

### Mean error by dataset and condition (F = failures)

| Dataset | Cond | n | Missing | ASTRAL-III | Asteroid | Two-stage | Calibrated fill-in | Calibrated ASTRID-2 (Python) | ASTRID-2 fixed + calibrated | ASTRID-2 fixed | ASTRID-2 released | BioNJ* | NJ* | MVR* |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| astral2-high | c2 | 10 | 0.33 | 0.122 | 0.270 | 0.143 | 0.189 | 0.180 | 0.181 | 0.337 | 0.992 | 0.218 | 0.221 | 0.223 |
| astral2-high | c4 | 10 | 0.63 | 0.200 | 0.532 | 0.204 | 0.263 | 0.287 | 0.276 | 0.422 | 0.980 | 0.267 | 0.222 (1F) | 0.269 |
| astral2-high | c8 | 10 | 0.82 | 0.259 | 0.669 | 0.291 | 0.365 | 0.402 | 0.410 | 0.568 | 0.960 | 0.378 | 0.376 (1F) | 0.375 |
| astral2-high | full | 10 | 0.00 | 0.067 | 0.072 | 0.073 | 0.074 | 0.074 | 0.073 | 0.073 | 0.073 | 0.071 | 0.073 | 0.074 |
| astral2-high | u2 | 10 | 0.00 | 0.140 | 0.145 | 0.146 | 0.161 | 0.161 | 0.164 | 0.164 | 0.164 | 0.157 | 0.163 | 0.154 |
| astral2-low | c2 | 10 | 0.33 | 0.170 | 0.272 | 0.160 | 0.217 | 0.199 | 0.194 | 0.292 | 0.994 | 0.262 | 0.263 | 0.264 |
| astral2-low | c4 | 10 | 0.63 | 0.183 | 0.444 | 0.193 | 0.228 | 0.225 | 0.224 | 0.341 | 0.984 | 0.265 | 0.265 | 0.264 |
| astral2-low | c8 | 10 | 0.82 | 0.242 | 0.620 | 0.222 | 0.293 | 0.337 | 0.332 | 0.371 | 0.964 | 0.321 (1F) | 0.322 (1F) | 0.321 (1F) |
| astral2-low | full | 10 | 0.00 | 0.140 | 0.147 | 0.149 | 0.149 | 0.149 | 0.148 | 0.148 | 0.148 | 0.189 | 0.185 | 0.190 |
| astral2-low | u2 | 10 | 0.00 | 0.151 | 0.162 | 0.162 | 0.167 | 0.167 | 0.166 | 0.166 | 0.166 | 0.213 | 0.208 | 0.212 |

## H1a: matrix incompleteness


### Masked minus unmasked error

| Dataset | Cond | Mask | Method | Mean diff [95% CI] | Fails after mask |
|---|---|---|---|---|---|
| astral2-high | c2 | between25 | NJ* | -0.004 [-0.013, +0.004] (n=10) | 0 |
| astral2-high | c2 | between25 | BioNJ* | -0.001 [-0.008, +0.006] (n=10) | 0 |
| astral2-high | c2 | between25 | MVR* | -0.004 [-0.009, +0.001] (n=10) | 0 |
| astral2-high | c2 | between25 | Calibrated ASTRID-2 (Python) | -0.009 [-0.029, +0.006] (n=10) | 0 |
| astral2-high | c2 | between50 | NJ* | -0.005 [-0.019, +0.008] (n=10) | 0 |
| astral2-high | c2 | between50 | BioNJ* | -0.005 [-0.020, +0.006] (n=10) | 0 |
| astral2-high | c2 | between50 | MVR* | -0.005 [-0.017, +0.008] (n=10) | 0 |
| astral2-high | c2 | between50 | Calibrated ASTRID-2 (Python) | -0.018 [-0.039, -0.001] (n=10) | 0 |
| astral2-high | c2 | uniform25 | NJ* | +0.005 [-0.000, +0.012] (n=10) | 0 |
| astral2-high | c2 | uniform25 | BioNJ* | +0.008 [+0.004, +0.013] (n=10) | 0 |
| astral2-high | c2 | uniform25 | MVR* | +0.002 [-0.003, +0.008] (n=10) | 0 |
| astral2-high | c2 | uniform25 | Calibrated ASTRID-2 (Python) | +0.014 [+0.002, +0.027] (n=10) | 0 |
| astral2-high | c2 | uniform50 | NJ* | +0.009 [+0.002, +0.018] (n=10) | 0 |
| astral2-high | c2 | uniform50 | BioNJ* | +0.010 [+0.006, +0.014] (n=10) | 0 |
| astral2-high | c2 | uniform50 | MVR* | +0.003 [-0.003, +0.008] (n=10) | 0 |
| astral2-high | c2 | uniform50 | Calibrated ASTRID-2 (Python) | +0.019 [+0.005, +0.033] (n=10) | 0 |
| astral2-high | c4 | between25 | NJ* | -0.002 [-0.012, +0.008] (n=9) | 0 |
| astral2-high | c4 | between25 | BioNJ* | -0.004 [-0.012, +0.005] (n=8) | 2 |
| astral2-high | c4 | between25 | MVR* | -0.000 [-0.010, +0.010] (n=10) | 0 |
| astral2-high | c4 | between25 | Calibrated ASTRID-2 (Python) | -0.036 [-0.050, -0.019] (n=10) | 0 |
| astral2-high | c4 | between50 | NJ* | +0.021 [+0.006, +0.037] (n=8) | 1 |
| astral2-high | c4 | between50 | BioNJ* | +0.012 [-0.001, +0.027] (n=10) | 0 |
| astral2-high | c4 | between50 | MVR* | +0.017 [-0.000, +0.034] (n=10) | 0 |
| astral2-high | c4 | between50 | Calibrated ASTRID-2 (Python) | -0.051 [-0.081, -0.023] (n=10) | 0 |
| astral2-high | c4 | uniform25 | NJ* | +0.003 [-0.005, +0.012] (n=9) | 0 |
| astral2-high | c4 | uniform25 | BioNJ* | +0.008 [-0.002, +0.017] (n=9) | 1 |
| astral2-high | c4 | uniform25 | MVR* | +0.004 [-0.002, +0.010] (n=10) | 0 |
| astral2-high | c4 | uniform25 | Calibrated ASTRID-2 (Python) | +0.008 [-0.012, +0.028] (n=10) | 0 |
| astral2-high | c4 | uniform50 | NJ* | +0.013 [+0.002, +0.025] (n=9) | 0 |
| astral2-high | c4 | uniform50 | BioNJ* | +0.016 [+0.005, +0.027] (n=10) | 0 |
| astral2-high | c4 | uniform50 | MVR* | +0.011 [+0.005, +0.016] (n=10) | 0 |
| astral2-high | c4 | uniform50 | Calibrated ASTRID-2 (Python) | +0.020 [+0.000, +0.040] (n=10) | 0 |
| astral2-high | c8 | between25 | NJ* | -0.006 [-0.014, +0.002] (n=9) | 0 |
| astral2-high | c8 | between25 | BioNJ* | -0.012 [-0.021, -0.004] (n=9) | 1 |
| astral2-high | c8 | between25 | MVR* | -0.001 [-0.013, +0.010] (n=10) | 0 |
| astral2-high | c8 | between25 | Calibrated ASTRID-2 (Python) | -0.008 [-0.019, +0.004] (n=10) | 0 |
| astral2-high | c8 | between50 | NJ* | -0.002 [-0.012, +0.009] (n=9) | 0 |
| astral2-high | c8 | between50 | BioNJ* | -0.016 [-0.031, -0.001] (n=9) | 1 |
| astral2-high | c8 | between50 | MVR* | +0.001 [-0.010, +0.013] (n=10) | 0 |
| astral2-high | c8 | between50 | Calibrated ASTRID-2 (Python) | -0.013 [-0.030, +0.001] (n=10) | 0 |
| astral2-high | c8 | uniform25 | NJ* | +0.014 [+0.002, +0.025] (n=9) | 0 |
| astral2-high | c8 | uniform25 | BioNJ* | +0.013 [-0.002, +0.027] (n=9) | 1 |
| astral2-high | c8 | uniform25 | MVR* | +0.019 [+0.008, +0.031] (n=10) | 0 |
| astral2-high | c8 | uniform25 | Calibrated ASTRID-2 (Python) | +0.031 [+0.017, +0.045] (n=10) | 0 |
| astral2-high | c8 | uniform50 | NJ* | +0.030 [+0.014, +0.045] (n=9) | 0 |
| astral2-high | c8 | uniform50 | BioNJ* | +0.023 [+0.008, +0.039] (n=10) | 0 |
| astral2-high | c8 | uniform50 | MVR* | +0.033 [+0.022, +0.046] (n=10) | 0 |
| astral2-high | c8 | uniform50 | Calibrated ASTRID-2 (Python) | +0.067 [+0.041, +0.096] (n=10) | 0 |
| astral2-low | c2 | between25 | NJ* | +0.003 [-0.003, +0.010] (n=10) | 0 |
| astral2-low | c2 | between25 | BioNJ* | -0.005 [-0.013, +0.003] (n=10) | 0 |
| astral2-low | c2 | between25 | MVR* | +0.003 [-0.005, +0.010] (n=10) | 0 |
| astral2-low | c2 | between25 | Calibrated ASTRID-2 (Python) | -0.009 [-0.017, -0.001] (n=10) | 0 |
| astral2-low | c2 | between50 | NJ* | -0.007 [-0.022, +0.006] (n=10) | 0 |
| astral2-low | c2 | between50 | BioNJ* | -0.011 [-0.025, +0.002] (n=10) | 0 |
| astral2-low | c2 | between50 | MVR* | -0.008 [-0.022, +0.003] (n=10) | 0 |
| astral2-low | c2 | between50 | Calibrated ASTRID-2 (Python) | -0.009 [-0.025, +0.006] (n=10) | 0 |
| astral2-low | c2 | uniform25 | NJ* | +0.001 [+0.000, +0.002] (n=10) | 0 |
| astral2-low | c2 | uniform25 | BioNJ* | +0.002 [+0.000, +0.005] (n=10) | 0 |
| astral2-low | c2 | uniform25 | MVR* | +0.000 [-0.002, +0.002] (n=10) | 0 |
| astral2-low | c2 | uniform25 | Calibrated ASTRID-2 (Python) | +0.001 [-0.006, +0.009] (n=10) | 0 |
| astral2-low | c2 | uniform50 | NJ* | +0.002 [-0.003, +0.007] (n=10) | 0 |
| astral2-low | c2 | uniform50 | BioNJ* | +0.004 [+0.001, +0.007] (n=10) | 0 |
| astral2-low | c2 | uniform50 | MVR* | +0.006 [+0.002, +0.010] (n=10) | 0 |
| astral2-low | c2 | uniform50 | Calibrated ASTRID-2 (Python) | +0.004 [-0.003, +0.011] (n=10) | 0 |
| astral2-low | c4 | between25 | NJ* | -0.002 [-0.006, +0.004] (n=10) | 0 |
| astral2-low | c4 | between25 | BioNJ* | +0.003 [-0.003, +0.011] (n=10) | 0 |
| astral2-low | c4 | between25 | MVR* | +0.004 [-0.003, +0.013] (n=10) | 0 |
| astral2-low | c4 | between25 | Calibrated ASTRID-2 (Python) | -0.002 [-0.015, +0.012] (n=10) | 0 |
| astral2-low | c4 | between50 | NJ* | +0.014 [-0.000, +0.029] (n=10) | 0 |
| astral2-low | c4 | between50 | BioNJ* | +0.012 [+0.003, +0.023] (n=10) | 0 |
| astral2-low | c4 | between50 | MVR* | +0.010 [+0.001, +0.021] (n=10) | 0 |
| astral2-low | c4 | between50 | Calibrated ASTRID-2 (Python) | -0.008 [-0.016, -0.000] (n=10) | 0 |
| astral2-low | c4 | uniform25 | NJ* | +0.005 [+0.002, +0.009] (n=10) | 0 |
| astral2-low | c4 | uniform25 | BioNJ* | +0.005 [+0.001, +0.009] (n=10) | 0 |
| astral2-low | c4 | uniform25 | MVR* | +0.003 [-0.005, +0.010] (n=10) | 0 |
| astral2-low | c4 | uniform25 | Calibrated ASTRID-2 (Python) | +0.011 [+0.001, +0.022] (n=10) | 0 |
| astral2-low | c4 | uniform50 | NJ* | +0.011 [+0.005, +0.017] (n=10) | 0 |
| astral2-low | c4 | uniform50 | BioNJ* | +0.012 [+0.009, +0.016] (n=10) | 0 |
| astral2-low | c4 | uniform50 | MVR* | +0.017 [+0.009, +0.025] (n=10) | 0 |
| astral2-low | c4 | uniform50 | Calibrated ASTRID-2 (Python) | +0.031 [+0.019, +0.043] (n=10) | 0 |
| astral2-low | c8 | between25 | NJ* | -0.004 [-0.013, +0.006] (n=9) | 1 |
| astral2-low | c8 | between25 | BioNJ* | -0.006 [-0.014, +0.004] (n=8) | 2 |
| astral2-low | c8 | between25 | MVR* | -0.006 [-0.010, -0.003] (n=9) | 0 |
| astral2-low | c8 | between25 | Calibrated ASTRID-2 (Python) | -0.003 [-0.012, +0.006] (n=10) | 0 |
| astral2-low | c8 | between50 | NJ* | -0.003 [-0.017, +0.010] (n=8) | 1 |
| astral2-low | c8 | between50 | BioNJ* | -0.007 [-0.020, +0.008] (n=9) | 1 |
| astral2-low | c8 | between50 | MVR* | -0.013 [-0.026, -0.001] (n=8) | 1 |
| astral2-low | c8 | between50 | Calibrated ASTRID-2 (Python) | -0.004 [-0.024, +0.013] (n=10) | 0 |
| astral2-low | c8 | uniform25 | NJ* | +0.012 [+0.006, +0.020] (n=9) | 1 |
| astral2-low | c8 | uniform25 | BioNJ* | +0.012 [+0.008, +0.016] (n=9) | 1 |
| astral2-low | c8 | uniform25 | MVR* | +0.015 [+0.008, +0.021] (n=9) | 1 |
| astral2-low | c8 | uniform25 | Calibrated ASTRID-2 (Python) | +0.017 [+0.011, +0.024] (n=10) | 0 |
| astral2-low | c8 | uniform50 | NJ* | +0.023 [+0.016, +0.031] (n=9) | 0 |
| astral2-low | c8 | uniform50 | BioNJ* | +0.022 [+0.009, +0.034] (n=9) | 1 |
| astral2-low | c8 | uniform50 | MVR* | +0.025 [+0.013, +0.037] (n=9) | 0 |
| astral2-low | c8 | uniform50 | Calibrated ASTRID-2 (Python) | +0.049 [+0.037, +0.063] (n=10) | 0 |

### Between-group minus uniform mask, same number of masked entries

| Dataset | Cond | Level | Method | Mean diff [95% CI] |
|---|---|---|---|---|
| astral2-high | c2 | 25% | NJ* | -0.009 [-0.022, +0.002] (n=10) |
| astral2-high | c2 | 25% | BioNJ* | -0.009 [-0.018, +0.000] (n=10) |
| astral2-high | c2 | 25% | MVR* | -0.006 [-0.013, +0.001] (n=10) |
| astral2-high | c2 | 25% | Calibrated ASTRID-2 (Python) | -0.023 [-0.042, -0.005] (n=10) |
| astral2-high | c2 | 50% | NJ* | -0.014 [-0.031, +0.002] (n=10) |
| astral2-high | c2 | 50% | BioNJ* | -0.015 [-0.031, -0.002] (n=10) |
| astral2-high | c2 | 50% | MVR* | -0.008 [-0.022, +0.006] (n=10) |
| astral2-high | c2 | 50% | Calibrated ASTRID-2 (Python) | -0.037 [-0.054, -0.019] (n=10) |
| astral2-high | c4 | 25% | NJ* | -0.007 [-0.018, +0.004] (n=10) |
| astral2-high | c4 | 25% | BioNJ* | -0.010 [-0.016, -0.004] (n=7) |
| astral2-high | c4 | 25% | MVR* | -0.004 [-0.014, +0.005] (n=10) |
| astral2-high | c4 | 25% | Calibrated ASTRID-2 (Python) | -0.044 [-0.056, -0.030] (n=10) |
| astral2-high | c4 | 50% | NJ* | +0.002 [-0.011, +0.014] (n=9) |
| astral2-high | c4 | 50% | BioNJ* | -0.004 [-0.019, +0.008] (n=10) |
| astral2-high | c4 | 50% | MVR* | +0.006 [-0.013, +0.024] (n=10) |
| astral2-high | c4 | 50% | Calibrated ASTRID-2 (Python) | -0.072 [-0.106, -0.038] (n=10) |
| astral2-high | c8 | 25% | NJ* | -0.024 [-0.038, -0.012] (n=10) |
| astral2-high | c8 | 25% | BioNJ* | -0.019 [-0.032, -0.005] (n=8) |
| astral2-high | c8 | 25% | MVR* | -0.020 [-0.028, -0.013] (n=10) |
| astral2-high | c8 | 25% | Calibrated ASTRID-2 (Python) | -0.039 [-0.057, -0.023] (n=10) |
| astral2-high | c8 | 50% | NJ* | -0.035 [-0.052, -0.019] (n=10) |
| astral2-high | c8 | 50% | BioNJ* | -0.039 [-0.054, -0.024] (n=9) |
| astral2-high | c8 | 50% | MVR* | -0.032 [-0.047, -0.017] (n=10) |
| astral2-high | c8 | 50% | Calibrated ASTRID-2 (Python) | -0.080 [-0.107, -0.055] (n=10) |
| astral2-low | c2 | 25% | NJ* | +0.003 [-0.003, +0.008] (n=10) |
| astral2-low | c2 | 25% | BioNJ* | -0.007 [-0.016, +0.002] (n=10) |
| astral2-low | c2 | 25% | MVR* | +0.003 [-0.005, +0.011] (n=10) |
| astral2-low | c2 | 25% | Calibrated ASTRID-2 (Python) | -0.010 [-0.019, -0.002] (n=10) |
| astral2-low | c2 | 50% | NJ* | -0.009 [-0.024, +0.003] (n=10) |
| astral2-low | c2 | 50% | BioNJ* | -0.015 [-0.030, -0.001] (n=10) |
| astral2-low | c2 | 50% | MVR* | -0.014 [-0.029, -0.001] (n=10) |
| astral2-low | c2 | 50% | Calibrated ASTRID-2 (Python) | -0.013 [-0.030, +0.005] (n=10) |
| astral2-low | c4 | 25% | NJ* | -0.007 [-0.013, -0.001] (n=10) |
| astral2-low | c4 | 25% | BioNJ* | -0.002 [-0.009, +0.005] (n=10) |
| astral2-low | c4 | 25% | MVR* | +0.001 [-0.005, +0.010] (n=10) |
| astral2-low | c4 | 25% | Calibrated ASTRID-2 (Python) | -0.014 [-0.029, +0.004] (n=10) |
| astral2-low | c4 | 50% | NJ* | +0.003 [-0.011, +0.019] (n=10) |
| astral2-low | c4 | 50% | BioNJ* | +0.000 [-0.011, +0.011] (n=10) |
| astral2-low | c4 | 50% | MVR* | -0.007 [-0.022, +0.007] (n=10) |
| astral2-low | c4 | 50% | Calibrated ASTRID-2 (Python) | -0.039 [-0.051, -0.027] (n=10) |
| astral2-low | c8 | 25% | NJ* | -0.017 [-0.026, -0.005] (n=9) |
| astral2-low | c8 | 25% | BioNJ* | -0.017 [-0.029, -0.005] (n=8) |
| astral2-low | c8 | 25% | MVR* | -0.021 [-0.026, -0.015] (n=9) |
| astral2-low | c8 | 25% | Calibrated ASTRID-2 (Python) | -0.021 [-0.033, -0.007] (n=10) |
| astral2-low | c8 | 50% | NJ* | -0.023 [-0.039, -0.010] (n=9) |
| astral2-low | c8 | 50% | BioNJ* | -0.029 [-0.045, -0.012] (n=9) |
| astral2-low | c8 | 50% | MVR* | -0.034 [-0.048, -0.020] (n=9) |
| astral2-low | c8 | 50% | Calibrated ASTRID-2 (Python) | -0.053 [-0.070, -0.036] (n=10) |

## H1b: averaging bias


### Change in the ASTRID gap (ASTRID = fixed ASTRID-2, equal to ASTRID on complete matrices)

| Dataset | Gap | Contrast | Mean diff [95% CI] |
|---|---|---|---|
| astral2-high | ASTRID − Asteroid | c2 − full | +0.067 [+0.032, +0.104] (n=10) |
| astral2-high | ASTRID − Asteroid | c2 − u2 | +0.048 [-0.006, +0.100] (n=10) |
| astral2-high | ASTRID − Asteroid | c4 − full | -0.110 [-0.150, -0.072] (n=10) |
| astral2-high | ASTRID − Asteroid | c8 − full | -0.102 [-0.147, -0.054] (n=10) |
| astral2-high | ASTRID − Asteroid | u2 − full | +0.019 [-0.006, +0.057] (n=10) |
| astral2-low | ASTRID − Asteroid | c2 − full | +0.019 [-0.029, +0.063] (n=10) |
| astral2-low | ASTRID − Asteroid | c2 − u2 | +0.017 [-0.030, +0.059] (n=10) |
| astral2-low | ASTRID − Asteroid | c4 − full | -0.105 [-0.141, -0.070] (n=10) |
| astral2-low | ASTRID − Asteroid | c8 − full | -0.251 [-0.300, -0.202] (n=10) |
| astral2-low | ASTRID − Asteroid | u2 − full | +0.003 [-0.005, +0.010] (n=10) |
| astral2-high | ASTRID − ASTRAL-III | c2 − full | +0.209 [+0.158, +0.268] (n=10) |
| astral2-high | ASTRID − ASTRAL-III | c2 − u2 | +0.191 [+0.120, +0.262] (n=10) |
| astral2-high | ASTRID − ASTRAL-III | c4 − full | +0.216 [+0.158, +0.275] (n=10) |
| astral2-high | ASTRID − ASTRAL-III | c8 − full | +0.302 [+0.243, +0.360] (n=10) |
| astral2-high | ASTRID − ASTRAL-III | u2 − full | +0.018 [-0.005, +0.047] (n=10) |
| astral2-low | ASTRID − ASTRAL-III | c2 − full | +0.115 [+0.068, +0.175] (n=10) |
| astral2-low | ASTRID − ASTRAL-III | c2 − u2 | +0.108 [+0.053, +0.176] (n=10) |
| astral2-low | ASTRID − ASTRAL-III | c4 − full | +0.150 [+0.129, +0.173] (n=10) |
| astral2-low | ASTRID − ASTRAL-III | c8 − full | +0.121 [+0.097, +0.151] (n=10) |
| astral2-low | ASTRID − ASTRAL-III | u2 − full | +0.006 [-0.009, +0.023] (n=10) |

### Pruned minus counterfactual matrix (same missing entries and contributing genes)

| Dataset | Cond | Method | Mean diff [95% CI] |
|---|---|---|---|
| astral2-high | c2 | NJ* | +0.084 [+0.057, +0.105] (n=10) |
| astral2-high | c2 | BioNJ* | +0.087 [+0.065, +0.107] (n=10) |
| astral2-high | c2 | MVR* | +0.094 [+0.067, +0.118] (n=10) |
| astral2-high | c2 | Calibrated fill-in | +0.018 [+0.001, +0.035] (n=10) |
| astral2-high | c4 | NJ* | +0.066 [+0.047, +0.085] (n=8) |
| astral2-high | c4 | BioNJ* | +0.071 [+0.053, +0.089] (n=7) |
| astral2-high | c4 | MVR* | +0.064 [+0.044, +0.086] (n=8) |
| astral2-high | c4 | Calibrated fill-in | +0.038 [+0.017, +0.060] (n=10) |
| astral2-high | c8 | NJ* | +0.070 [+0.042, +0.093] (n=8) |
| astral2-high | c8 | BioNJ* | +0.092 [+0.057, +0.122] (n=9) |
| astral2-high | c8 | MVR* | +0.091 [+0.060, +0.117] (n=8) |
| astral2-high | c8 | Calibrated fill-in | +0.061 [+0.033, +0.094] (n=10) |
| astral2-low | c2 | NJ* | +0.076 [+0.061, +0.093] (n=10) |
| astral2-low | c2 | BioNJ* | +0.071 [+0.054, +0.090] (n=10) |
| astral2-low | c2 | MVR* | +0.074 [+0.057, +0.093] (n=10) |
| astral2-low | c2 | Calibrated fill-in | -0.000 [-0.008, +0.008] (n=10) |
| astral2-low | c4 | NJ* | +0.055 [+0.030, +0.084] (n=6) |
| astral2-low | c4 | BioNJ* | +0.055 [+0.029, +0.081] (n=6) |
| astral2-low | c4 | MVR* | +0.067 [+0.039, +0.094] (n=5) |
| astral2-low | c4 | Calibrated fill-in | -0.004 [-0.021, +0.014] (n=10) |
| astral2-low | c8 | NJ* | +0.067 [+0.035, +0.121] (n=3) |
| astral2-low | c8 | BioNJ* | +0.010 [-0.078, +0.089] (n=4) |
| astral2-low | c8 | MVR* | - |
| astral2-low | c8 | Calibrated fill-in | +0.014 [-0.001, +0.028] (n=10) |

## H2: calibrated fill-in


### Paired differences on study-combination data

| Comparison | Subset | Mean diff [95% CI] |
|---|---|---|
| Calibrated fill-in − ASTRID-2 fixed | all | -0.129 [-0.147, -0.112] (n=60) |
| Calibrated fill-in − ASTRID-2 fixed | astral2-high | -0.170 [-0.194, -0.147] (n=30) |
| Calibrated fill-in − ASTRID-2 fixed | astral2-low | -0.089 [-0.104, -0.074] (n=30) |
| Calibrated fill-in − ASTRID-2 fixed | astral2-high c2 | -0.148 [-0.184, -0.114] (n=10) |
| Calibrated fill-in − ASTRID-2 fixed | astral2-high c4 | -0.159 [-0.201, -0.116] (n=10) |
| Calibrated fill-in − ASTRID-2 fixed | astral2-high c8 | -0.203 [-0.244, -0.163] (n=10) |
| Calibrated fill-in − ASTRID-2 fixed | astral2-low c2 | -0.076 [-0.102, -0.053] (n=10) |
| Calibrated fill-in − ASTRID-2 fixed | astral2-low c4 | -0.113 [-0.138, -0.092] (n=10) |
| Calibrated fill-in − ASTRID-2 fixed | astral2-low c8 | -0.077 [-0.103, -0.059] (n=10) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | all | -0.119 [-0.136, -0.101] (n=60) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | astral2-high | -0.153 [-0.175, -0.131] (n=30) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | astral2-low | -0.084 [-0.105, -0.064] (n=30) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | astral2-high c2 | -0.157 [-0.196, -0.121] (n=10) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | astral2-high c4 | -0.146 [-0.187, -0.102] (n=10) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | astral2-high c8 | -0.158 [-0.190, -0.127] (n=10) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | astral2-low c2 | -0.098 [-0.132, -0.072] (n=10) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | astral2-low c4 | -0.117 [-0.140, -0.097] (n=10) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | astral2-low c8 | -0.038 [-0.072, -0.007] (n=10) |
| Calibrated fill-in − NJ* | all | -0.026 [-0.038, -0.015] (n=57) |
| Calibrated fill-in − NJ* | astral2-high | -0.014 [-0.030, +0.001] (n=28) |
| Calibrated fill-in − NJ* | astral2-low | -0.038 [-0.054, -0.024] (n=29) |
| Calibrated fill-in − NJ* | astral2-high c2 | -0.031 [-0.060, +0.001] (n=10) |
| Calibrated fill-in − NJ* | astral2-high c4 | -0.007 [-0.032, +0.018] (n=9) |
| Calibrated fill-in − NJ* | astral2-high c8 | -0.002 [-0.026, +0.022] (n=9) |
| Calibrated fill-in − NJ* | astral2-low c2 | -0.046 [-0.072, -0.022] (n=10) |
| Calibrated fill-in − NJ* | astral2-low c4 | -0.037 [-0.063, -0.014] (n=10) |
| Calibrated fill-in − NJ* | astral2-low c8 | -0.030 [-0.059, -0.005] (n=9) |
| Calibrated fill-in − BioNJ* | all | -0.026 [-0.038, -0.015] (n=59) |
| Calibrated fill-in − BioNJ* | astral2-high | -0.015 [-0.030, +0.002] (n=30) |
| Calibrated fill-in − BioNJ* | astral2-low | -0.038 [-0.054, -0.023] (n=29) |
| Calibrated fill-in − BioNJ* | astral2-high c2 | -0.029 [-0.057, +0.003] (n=10) |
| Calibrated fill-in − BioNJ* | astral2-high c4 | -0.004 [-0.027, +0.022] (n=10) |
| Calibrated fill-in − BioNJ* | astral2-high c8 | -0.013 [-0.037, +0.013] (n=10) |
| Calibrated fill-in − BioNJ* | astral2-low c2 | -0.045 [-0.073, -0.019] (n=10) |
| Calibrated fill-in − BioNJ* | astral2-low c4 | -0.037 [-0.061, -0.015] (n=10) |
| Calibrated fill-in − BioNJ* | astral2-low c8 | -0.030 [-0.060, -0.006] (n=9) |
| Calibrated fill-in − MVR* | all | -0.027 [-0.038, -0.015] (n=59) |
| Calibrated fill-in − MVR* | astral2-high | -0.016 [-0.032, +0.001] (n=30) |
| Calibrated fill-in − MVR* | astral2-low | -0.038 [-0.052, -0.024] (n=29) |
| Calibrated fill-in − MVR* | astral2-high c2 | -0.033 [-0.063, +0.001] (n=10) |
| Calibrated fill-in − MVR* | astral2-high c4 | -0.006 [-0.029, +0.020] (n=10) |
| Calibrated fill-in − MVR* | astral2-high c8 | -0.009 [-0.035, +0.019] (n=10) |
| Calibrated fill-in − MVR* | astral2-low c2 | -0.047 [-0.074, -0.021] (n=10) |
| Calibrated fill-in − MVR* | astral2-low c4 | -0.036 [-0.054, -0.019] (n=10) |
| Calibrated fill-in − MVR* | astral2-low c8 | -0.030 [-0.058, -0.005] (n=9) |

## H3: two-stage method


### Paired differences on study-combination data

| Comparison | Subset | Mean diff [95% CI] |
|---|---|---|
| Two-stage − Calibrated fill-in | all | -0.057 [-0.065, -0.049] (n=60) |
| Two-stage − Calibrated fill-in | astral2-high | -0.060 [-0.072, -0.048] (n=30) |
| Two-stage − Calibrated fill-in | astral2-low | -0.054 [-0.066, -0.042] (n=30) |
| Two-stage − Calibrated fill-in | astral2-high c2 | -0.046 [-0.070, -0.026] (n=10) |
| Two-stage − Calibrated fill-in | astral2-high c4 | -0.059 [-0.072, -0.046] (n=10) |
| Two-stage − Calibrated fill-in | astral2-high c8 | -0.074 [-0.097, -0.054] (n=10) |
| Two-stage − Calibrated fill-in | astral2-low c2 | -0.057 [-0.080, -0.033] (n=10) |
| Two-stage − Calibrated fill-in | astral2-low c4 | -0.034 [-0.051, -0.018] (n=10) |
| Two-stage − Calibrated fill-in | astral2-low c8 | -0.071 [-0.089, -0.058] (n=10) |
| Two-stage − Asteroid | all | -0.265 [-0.299, -0.231] (n=60) |
| Two-stage − Asteroid | astral2-high | -0.277 [-0.324, -0.229] (n=30) |
| Two-stage − Asteroid | astral2-low | -0.253 [-0.304, -0.203] (n=30) |
| Two-stage − Asteroid | astral2-high c2 | -0.127 [-0.152, -0.096] (n=10) |
| Two-stage − Asteroid | astral2-high c4 | -0.328 [-0.380, -0.279] (n=10) |
| Two-stage − Asteroid | astral2-high c8 | -0.377 [-0.423, -0.318] (n=10) |
| Two-stage − Asteroid | astral2-low c2 | -0.112 [-0.155, -0.069] (n=10) |
| Two-stage − Asteroid | astral2-low c4 | -0.251 [-0.280, -0.227] (n=10) |
| Two-stage − Asteroid | astral2-low c8 | -0.398 [-0.451, -0.340] (n=10) |
| Two-stage − NJ* | all | -0.082 [-0.093, -0.071] (n=57) |
| Two-stage − NJ* | astral2-high | -0.075 [-0.091, -0.060] (n=28) |
| Two-stage − NJ* | astral2-low | -0.089 [-0.104, -0.073] (n=29) |
| Two-stage − NJ* | astral2-high c2 | -0.078 [-0.109, -0.045] (n=10) |
| Two-stage − NJ* | astral2-high c4 | -0.071 [-0.093, -0.049] (n=9) |
| Two-stage − NJ* | astral2-high c8 | -0.077 [-0.103, -0.048] (n=9) |
| Two-stage − NJ* | astral2-low c2 | -0.103 [-0.124, -0.083] (n=10) |
| Two-stage − NJ* | astral2-low c4 | -0.072 [-0.098, -0.044] (n=10) |
| Two-stage − NJ* | astral2-low c8 | -0.094 [-0.124, -0.067] (n=9) |
| Two-stage − BioNJ* | all | -0.082 [-0.093, -0.070] (n=59) |
| Two-stage − BioNJ* | astral2-high | -0.075 [-0.091, -0.058] (n=30) |
| Two-stage − BioNJ* | astral2-low | -0.089 [-0.103, -0.073] (n=29) |
| Two-stage − BioNJ* | astral2-high c2 | -0.075 [-0.103, -0.046] (n=10) |
| Two-stage − BioNJ* | astral2-high c4 | -0.063 [-0.087, -0.037] (n=10) |
| Two-stage − BioNJ* | astral2-high c8 | -0.087 [-0.113, -0.057] (n=10) |
| Two-stage − BioNJ* | astral2-low c2 | -0.102 [-0.125, -0.082] (n=10) |
| Two-stage − BioNJ* | astral2-low c4 | -0.071 [-0.093, -0.047] (n=10) |
| Two-stage − BioNJ* | astral2-low c8 | -0.094 [-0.126, -0.067] (n=9) |
| Two-stage − MVR* | all | -0.082 [-0.093, -0.071] (n=59) |
| Two-stage − MVR* | astral2-high | -0.076 [-0.092, -0.060] (n=30) |
| Two-stage − MVR* | astral2-low | -0.089 [-0.104, -0.074] (n=29) |
| Two-stage − MVR* | astral2-high c2 | -0.080 [-0.110, -0.047] (n=10) |
| Two-stage − MVR* | astral2-high c4 | -0.065 [-0.090, -0.039] (n=10) |
| Two-stage − MVR* | astral2-high c8 | -0.083 [-0.110, -0.054] (n=10) |
| Two-stage − MVR* | astral2-low c2 | -0.104 [-0.125, -0.084] (n=10) |
| Two-stage − MVR* | astral2-low c4 | -0.071 [-0.091, -0.048] (n=10) |
| Two-stage − MVR* | astral2-low c8 | -0.094 [-0.123, -0.066] (n=9) |
| Two-stage − ASTRAL-III | all | +0.006 [-0.006, +0.019] (n=60) |
| Two-stage − ASTRAL-III | astral2-high | +0.019 [+0.001, +0.037] (n=30) |
| Two-stage − ASTRAL-III | astral2-low | -0.006 [-0.023, +0.011] (n=30) |
| Two-stage − ASTRAL-III | astral2-high c2 | +0.021 [-0.004, +0.052] (n=10) |
| Two-stage − ASTRAL-III | astral2-high c4 | +0.004 [-0.025, +0.037] (n=10) |
| Two-stage − ASTRAL-III | astral2-high c8 | +0.032 [+0.001, +0.061] (n=10) |
| Two-stage − ASTRAL-III | astral2-low c2 | -0.009 [-0.037, +0.020] (n=10) |
| Two-stage − ASTRAL-III | astral2-low c4 | +0.010 [-0.011, +0.032] (n=10) |
| Two-stage − ASTRAL-III | astral2-low c8 | -0.019 [-0.057, +0.016] (n=10) |

### Main comparisons by ILS level

| Dataset | ILS | Comparison | Mean diff [95% CI] |
|---|---|---|---|
| astral2-high | high | Calibrated fill-in − ASTRID-2 fixed | -0.170 [-0.194, -0.147] (n=30) |
| astral2-high | high | Two-stage − Calibrated fill-in | -0.060 [-0.072, -0.048] (n=30) |
| astral2-high | high | Two-stage − Asteroid | -0.277 [-0.324, -0.229] (n=30) |
| astral2-low | low | Calibrated fill-in − ASTRID-2 fixed | -0.089 [-0.104, -0.074] (n=30) |
| astral2-low | low | Two-stage − Calibrated fill-in | -0.054 [-0.066, -0.042] (n=30) |
| astral2-low | low | Two-stage − Asteroid | -0.253 [-0.304, -0.203] (n=30) |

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
