# Step 5 extended experiments: nQD

1321 runs: njm 200, nute 240, onekp 41, simphy 840

### SimPhy: mean error by condition (both ILS levels and gene-tree kinds; F = failures)

| Cond | n | Missing | ASTRAL-III | Asteroid | Two-stage | Calibrated fill-in | Calibrated ASTRID-2 (Python) | ASTRID-2 fixed | BioNJ* | TREE-QMC | Quartet method (full) | Quartet method (partial) | SDM + MVR* | SDM + BioNJ* | Four-point + FastME | MVR* (D²/N) | MVR* (empirical var) | Concatenation (FastTree) | Concatenation (IQ-TREE 2) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| full | 40 | 0.00 | 0.021 | 0.020 | 0.020 | 0.023 | 0.023 | 0.020 | 0.018 | 0.018 | 0.023 | 0.023 | - | - | 0.020 | 0.019 | 0.018 | 0.067 | 0.149 |
| c2_b0 | 40 | 0.31 | 0.096 | 0.172 | 0.123 | 0.234 | 0.234 | 0.265 | 0.293 | 0.139 | 0.237 | 0.243 | 0.153 (32F) | 0.139 (32F) | - | 0.279 | 0.266 | 0.142 | 0.213 |
| c2_b0.3 | 40 | 0.29 | 0.059 | 0.055 | 0.047 | 0.211 | 0.209 | 0.228 | 0.263 | 0.110 | 0.226 | 0.223 | 0.073 | 0.070 | - | 0.247 | 0.253 | 0.116 | 0.193 |
| c2_b0.6 | 40 | 0.20 | 0.042 | 0.038 | 0.036 | 0.129 | 0.116 | 0.138 | 0.172 | 0.058 | 0.149 | 0.141 | 0.046 | 0.043 | - | 0.192 | 0.174 | 0.112 | 0.186 |
| c4_b0 | 40 | 0.64 | 0.182 | 0.421 | 0.228 | 0.397 | 0.434 | 0.429 | 0.448 | 0.278 | 0.453 | 0.459 | 0.364 (39F) | - | - | 0.436 | 0.438 | 0.177 | 0.087 |
| c4_b0.3 | 40 | 0.59 | 0.103 | 0.250 | 0.089 | 0.321 | 0.374 | 0.322 | 0.349 (2F) | 0.205 | 0.447 | 0.431 | 0.155 (24F) | 0.159 (24F) | - | 0.357 (4F) | 0.367 (3F) | 0.152 | 0.186 |
| c4_b0.6 | 40 | 0.41 | 0.065 | 0.064 | 0.068 | 0.188 | 0.192 | 0.204 | 0.209 (3F) | 0.090 | 0.159 | 0.146 | 0.079 (8F) | 0.097 (8F) | - | 0.198 (1F) | 0.198 (1F) | 0.143 | 0.171 |
| c8_b0 | 40 | 0.80 | 0.180 | 0.443 | 0.237 | 0.368 | 0.445 | 0.344 | 0.399 (14F) | 0.329 | 0.471 | 0.560 | - | - | - | 0.385 (20F) | 0.388 (9F) | 0.191 | 0.203 |
| c8_b0.3 | 40 | 0.75 | 0.129 | 0.264 | 0.102 | 0.261 | 0.289 | 0.243 | 0.233 (33F) | 0.230 | 0.412 | 0.279 | 0.187 (32F) | 0.267 (32F) | - | 0.231 (33F) | 0.268 (31F) | 0.156 | 0.210 |
| c8_b0.6 | 40 | 0.53 | 0.079 | 0.096 | 0.063 | 0.141 | 0.138 | 0.153 | 0.217 (32F) | 0.101 | 0.131 | 0.081 | 0.124 (17F) | 0.170 (21F) | - | 0.192 (26F) | 0.164 (31F) | 0.148 | 0.237 |
| c4_b0_o0.02 | 40 | 0.44 | 0.246 | 0.311 | 0.226 | 0.343 | 0.346 | 0.374 | 0.401 | 0.274 | 0.387 | 0.408 | 0.348 (38F) | 0.411 (38F) | - | 0.435 | 0.372 | 0.258 | 0.254 |
| c4_b0_o0.05 | 40 | 0.15 | 0.274 | 0.167 | 0.160 | 0.249 | 0.241 | 0.256 | 0.297 | 0.223 | 0.263 | 0.264 | 0.298 (30F) | 0.305 (30F) | - | 0.401 | 0.269 | 0.291 | 0.237 |
| c4_b0_o0.1 | 40 | 0.07 | 0.249 | 0.142 | 0.167 | 0.206 | 0.210 | 0.211 | 0.227 | 0.187 | 0.215 | 0.216 | 0.301 (26F) | 0.309 (26F) | 0.218 (37F) | 0.362 | 0.236 | 0.271 | 0.181 |
| c8_b0_o0.02 | 40 | 0.72 | 0.254 | 0.401 | 0.227 | 0.360 | 0.441 | 0.366 | 0.408 (5F) | 0.296 | 0.458 | 0.505 | - | - | - | 0.389 (10F) | 0.412 (7F) | 0.220 | 0.268 |
| c8_b0_o0.05 | 40 | 0.59 | 0.282 | 0.334 | 0.204 | 0.337 | 0.384 | 0.363 | 0.421 (3F) | 0.279 | 0.426 | 0.420 | 0.270 (38F) | 0.353 (38F) | - | 0.391 (2F) | 0.386 (3F) | 0.324 | 0.303 |
| c8_b0_o0.1 | 40 | 0.46 | 0.289 | 0.219 | 0.185 | 0.305 | 0.335 | 0.353 | 0.388 | 0.220 | 0.372 | 0.339 | 0.325 (36F) | 0.331 (36F) | - | 0.376 | 0.369 (1F) | 0.302 | 0.265 |
| uniform40 | 40 | 0.00 | 0.023 | 0.027 | 0.027 | 0.029 | 0.029 | 0.029 | 0.024 | 0.028 | 0.029 | 0.029 | - | - | 0.029 | 0.025 | 0.025 | 0.090 | 0.152 |
| nute55 | 40 | 0.00 | 0.031 | 0.031 | 0.028 | 0.015 | 0.015 | 0.015 | 0.013 | 0.029 | 0.016 | 0.016 | - | - | 0.015 | 0.012 | 0.013 | 0.086 | 0.200 |
| nute95 | 40 | 0.00 | 0.122 | 0.112 | 0.103 | 0.039 | 0.039 | 0.031 | 0.028 | 0.113 | 0.040 | 0.040 | - | - | 0.033 | 0.027 | 0.035 | 0.219 | 0.255 |
| morel40 | 40 | 0.00 | 0.031 | 0.016 | 0.016 | 0.037 | 0.037 | 0.041 | 0.033 | 0.024 | 0.030 | 0.030 | - | - | 0.036 | 0.029 | 0.029 | 0.092 | 0.119 |
| u2 | 40 | 0.00 | 0.031 | 0.025 | 0.025 | 0.036 | 0.036 | 0.033 | 0.029 | 0.024 | 0.030 | 0.030 | - | - | 0.034 | 0.027 | 0.027 | 0.088 | 0.188 |

## H1a on SimPhy


### Error minus the unpruned error, same replicate

| Cond | Method | Mean diff [95% CI] |
|---|---|---|
| c2_b0 | ASTRAL-III | +0.075 [+0.056, +0.096] (n=40) |
| c2_b0 | Two-stage | +0.103 [+0.074, +0.132] (n=40) |
| c2_b0 | Calibrated fill-in | +0.211 [+0.165, +0.256] (n=40) |
| c2_b0 | ASTRID-2 fixed | +0.245 [+0.201, +0.286] (n=40) |
| c2_b0 | Asteroid | +0.152 [+0.121, +0.182] (n=40) |
| c2_b0.3 | ASTRAL-III | +0.038 [+0.021, +0.056] (n=40) |
| c2_b0.3 | Two-stage | +0.027 [+0.013, +0.047] (n=40) |
| c2_b0.3 | Calibrated fill-in | +0.189 [+0.152, +0.227] (n=40) |
| c2_b0.3 | ASTRID-2 fixed | +0.208 [+0.172, +0.245] (n=40) |
| c2_b0.3 | Asteroid | +0.036 [+0.021, +0.052] (n=40) |
| c2_b0.6 | ASTRAL-III | +0.021 [+0.009, +0.035] (n=40) |
| c2_b0.6 | Two-stage | +0.017 [+0.007, +0.028] (n=40) |
| c2_b0.6 | Calibrated fill-in | +0.106 [+0.079, +0.137] (n=40) |
| c2_b0.6 | ASTRID-2 fixed | +0.118 [+0.090, +0.150] (n=40) |
| c2_b0.6 | Asteroid | +0.018 [+0.009, +0.030] (n=40) |
| c4_b0 | ASTRAL-III | +0.161 [+0.128, +0.192] (n=40) |
| c4_b0 | Two-stage | +0.209 [+0.177, +0.244] (n=40) |
| c4_b0 | Calibrated fill-in | +0.374 [+0.343, +0.405] (n=40) |
| c4_b0 | ASTRID-2 fixed | +0.409 [+0.381, +0.439] (n=40) |
| c4_b0 | Asteroid | +0.401 [+0.381, +0.419] (n=40) |
| c4_b0.3 | ASTRAL-III | +0.082 [+0.060, +0.104] (n=40) |
| c4_b0.3 | Two-stage | +0.069 [+0.051, +0.088] (n=40) |
| c4_b0.3 | Calibrated fill-in | +0.298 [+0.267, +0.327] (n=40) |
| c4_b0.3 | ASTRID-2 fixed | +0.302 [+0.267, +0.334] (n=40) |
| c4_b0.3 | Asteroid | +0.231 [+0.213, +0.250] (n=40) |
| c4_b0.6 | ASTRAL-III | +0.044 [+0.030, +0.061] (n=40) |
| c4_b0.6 | Two-stage | +0.048 [+0.032, +0.068] (n=40) |
| c4_b0.6 | Calibrated fill-in | +0.166 [+0.142, +0.190] (n=40) |
| c4_b0.6 | ASTRID-2 fixed | +0.184 [+0.159, +0.209] (n=40) |
| c4_b0.6 | Asteroid | +0.044 [+0.032, +0.057] (n=40) |
| c8_b0 | ASTRAL-III | +0.159 [+0.128, +0.191] (n=40) |
| c8_b0 | Two-stage | +0.218 [+0.185, +0.252] (n=40) |
| c8_b0 | Calibrated fill-in | +0.345 [+0.316, +0.375] (n=40) |
| c8_b0 | ASTRID-2 fixed | +0.325 [+0.295, +0.355] (n=40) |
| c8_b0 | Asteroid | +0.424 [+0.405, +0.441] (n=40) |
| c8_b0.3 | ASTRAL-III | +0.108 [+0.087, +0.129] (n=40) |
| c8_b0.3 | Two-stage | +0.082 [+0.063, +0.105] (n=40) |
| c8_b0.3 | Calibrated fill-in | +0.238 [+0.212, +0.264] (n=40) |
| c8_b0.3 | ASTRID-2 fixed | +0.224 [+0.196, +0.251] (n=40) |
| c8_b0.3 | Asteroid | +0.245 [+0.221, +0.268] (n=40) |
| c8_b0.6 | ASTRAL-III | +0.058 [+0.040, +0.079] (n=40) |
| c8_b0.6 | Two-stage | +0.043 [+0.030, +0.058] (n=40) |
| c8_b0.6 | Calibrated fill-in | +0.118 [+0.099, +0.138] (n=40) |
| c8_b0.6 | ASTRID-2 fixed | +0.134 [+0.113, +0.157] (n=40) |
| c8_b0.6 | Asteroid | +0.077 [+0.061, +0.093] (n=40) |
| c4_b0_o0.02 | ASTRAL-III | +0.225 [+0.189, +0.262] (n=40) |
| c4_b0_o0.02 | Two-stage | +0.206 [+0.171, +0.246] (n=40) |
| c4_b0_o0.02 | Calibrated fill-in | +0.320 [+0.286, +0.354] (n=40) |
| c4_b0_o0.02 | ASTRID-2 fixed | +0.354 [+0.324, +0.386] (n=40) |
| c4_b0_o0.02 | Asteroid | +0.292 [+0.263, +0.319] (n=40) |
| c4_b0_o0.05 | ASTRAL-III | +0.253 [+0.208, +0.299] (n=40) |
| c4_b0_o0.05 | Two-stage | +0.141 [+0.101, +0.183] (n=40) |
| c4_b0_o0.05 | Calibrated fill-in | +0.227 [+0.191, +0.263] (n=40) |
| c4_b0_o0.05 | ASTRID-2 fixed | +0.236 [+0.197, +0.273] (n=40) |
| c4_b0_o0.05 | Asteroid | +0.148 [+0.109, +0.188] (n=40) |
| c4_b0_o0.1 | ASTRAL-III | +0.227 [+0.184, +0.272] (n=40) |
| c4_b0_o0.1 | Two-stage | +0.147 [+0.110, +0.186] (n=40) |
| c4_b0_o0.1 | Calibrated fill-in | +0.183 [+0.149, +0.217] (n=40) |
| c4_b0_o0.1 | ASTRID-2 fixed | +0.191 [+0.153, +0.228] (n=40) |
| c4_b0_o0.1 | Asteroid | +0.122 [+0.090, +0.155] (n=40) |
| c8_b0_o0.02 | ASTRAL-III | +0.233 [+0.200, +0.267] (n=40) |
| c8_b0_o0.02 | Two-stage | +0.207 [+0.171, +0.243] (n=40) |
| c8_b0_o0.02 | Calibrated fill-in | +0.337 [+0.309, +0.364] (n=40) |
| c8_b0_o0.02 | ASTRID-2 fixed | +0.346 [+0.320, +0.372] (n=40) |
| c8_b0_o0.02 | Asteroid | +0.381 [+0.354, +0.409] (n=40) |
| c8_b0_o0.05 | ASTRAL-III | +0.261 [+0.214, +0.310] (n=40) |
| c8_b0_o0.05 | Two-stage | +0.184 [+0.148, +0.221] (n=40) |
| c8_b0_o0.05 | Calibrated fill-in | +0.314 [+0.282, +0.345] (n=40) |
| c8_b0_o0.05 | ASTRID-2 fixed | +0.343 [+0.311, +0.374] (n=40) |
| c8_b0_o0.05 | Asteroid | +0.314 [+0.281, +0.346] (n=40) |
| c8_b0_o0.1 | ASTRAL-III | +0.268 [+0.218, +0.319] (n=40) |
| c8_b0_o0.1 | Two-stage | +0.165 [+0.128, +0.203] (n=40) |
| c8_b0_o0.1 | Calibrated fill-in | +0.282 [+0.250, +0.317] (n=40) |
| c8_b0_o0.1 | ASTRID-2 fixed | +0.333 [+0.297, +0.372] (n=40) |
| c8_b0_o0.1 | Asteroid | +0.200 [+0.165, +0.235] (n=40) |
| uniform40 | ASTRAL-III | +0.002 [-0.001, +0.005] (n=40) |
| uniform40 | Two-stage | +0.008 [+0.000, +0.015] (n=40) |
| uniform40 | Calibrated fill-in | +0.006 [-0.003, +0.016] (n=40) |
| uniform40 | ASTRID-2 fixed | +0.010 [+0.000, +0.020] (n=40) |
| uniform40 | Asteroid | +0.008 [+0.001, +0.015] (n=40) |
| nute55 | ASTRAL-III | +0.009 [+0.001, +0.020] (n=40) |
| nute55 | Two-stage | +0.008 [+0.002, +0.016] (n=40) |
| nute55 | Calibrated fill-in | -0.008 [-0.016, +0.001] (n=40) |
| nute55 | ASTRID-2 fixed | -0.005 [-0.014, +0.004] (n=40) |
| nute55 | Asteroid | +0.011 [+0.003, +0.022] (n=40) |
| nute95 | ASTRAL-III | +0.100 [+0.073, +0.130] (n=40) |
| nute95 | Two-stage | +0.083 [+0.065, +0.101] (n=40) |
| nute95 | Calibrated fill-in | +0.016 [+0.002, +0.032] (n=40) |
| nute95 | ASTRID-2 fixed | +0.011 [+0.001, +0.023] (n=40) |
| nute95 | Asteroid | +0.093 [+0.074, +0.113] (n=40) |
| morel40 | ASTRAL-III | +0.010 [+0.004, +0.016] (n=40) |
| morel40 | Two-stage | -0.004 [-0.009, +0.000] (n=40) |
| morel40 | Calibrated fill-in | +0.015 [+0.004, +0.026] (n=40) |
| morel40 | ASTRID-2 fixed | +0.021 [+0.011, +0.034] (n=40) |
| morel40 | Asteroid | -0.004 [-0.009, +0.000] (n=40) |
| u2 | ASTRAL-III | +0.010 [+0.003, +0.019] (n=40) |
| u2 | Two-stage | +0.005 [-0.003, +0.013] (n=40) |
| u2 | Calibrated fill-in | +0.013 [+0.005, +0.022] (n=40) |
| u2 | ASTRID-2 fixed | +0.013 [+0.005, +0.023] (n=40) |
| u2 | Asteroid | +0.005 [-0.003, +0.014] (n=40) |

### Between-group minus uniform mask, same number of masked entries

| Cond | Level | Method | Mean diff [95% CI] |
|---|---|---|---|
| c2_b0 | 25% | Calibrated ASTRID-2 (Python) | +0.004 [-0.010, +0.022] (n=40) |
| c2_b0 | 25% | BioNJ* | -0.005 [-0.022, +0.010] (n=40) |
| c2_b0 | 50% | Calibrated ASTRID-2 (Python) | -0.011 [-0.025, +0.004] (n=40) |
| c2_b0 | 50% | BioNJ* | -0.007 [-0.024, +0.010] (n=40) |
| c2_b0.3 | 25% | Calibrated ASTRID-2 (Python) | +0.004 [-0.010, +0.019] (n=40) |
| c2_b0.3 | 25% | BioNJ* | -0.008 [-0.023, +0.007] (n=40) |
| c2_b0.3 | 50% | Calibrated ASTRID-2 (Python) | -0.001 [-0.018, +0.016] (n=40) |
| c2_b0.3 | 50% | BioNJ* | +0.003 [-0.014, +0.020] (n=40) |
| c2_b0.6 | 25% | Calibrated ASTRID-2 (Python) | -0.006 [-0.020, +0.008] (n=40) |
| c2_b0.6 | 25% | BioNJ* | -0.006 [-0.019, +0.007] (n=40) |
| c2_b0.6 | 50% | Calibrated ASTRID-2 (Python) | -0.003 [-0.023, +0.018] (n=40) |
| c2_b0.6 | 50% | BioNJ* | -0.012 [-0.026, +0.002] (n=40) |
| c4_b0 | 25% | Calibrated ASTRID-2 (Python) | -0.002 [-0.014, +0.011] (n=40) |
| c4_b0 | 25% | BioNJ* | -0.009 [-0.018, -0.000] (n=38) |
| c4_b0 | 50% | Calibrated ASTRID-2 (Python) | -0.026 [-0.044, -0.011] (n=40) |
| c4_b0 | 50% | BioNJ* | -0.026 [-0.042, -0.010] (n=38) |
| c4_b0.3 | 25% | Calibrated ASTRID-2 (Python) | -0.017 [-0.029, -0.005] (n=40) |
| c4_b0.3 | 25% | BioNJ* | +0.010 [-0.009, +0.028] (n=37) |
| c4_b0.3 | 50% | Calibrated ASTRID-2 (Python) | -0.007 [-0.022, +0.007] (n=40) |
| c4_b0.3 | 50% | BioNJ* | -0.000 [-0.014, +0.014] (n=37) |
| c4_b0.6 | 25% | Calibrated ASTRID-2 (Python) | -0.005 [-0.023, +0.013] (n=40) |
| c4_b0.6 | 25% | BioNJ* | -0.000 [-0.017, +0.017] (n=34) |
| c4_b0.6 | 50% | Calibrated ASTRID-2 (Python) | -0.007 [-0.024, +0.009] (n=40) |
| c4_b0.6 | 50% | BioNJ* | +0.012 [-0.009, +0.033] (n=33) |
| c8_b0 | 25% | Calibrated ASTRID-2 (Python) | -0.005 [-0.016, +0.007] (n=40) |
| c8_b0 | 25% | BioNJ* | +0.000 [-0.018, +0.017] (n=18) |
| c8_b0 | 50% | Calibrated ASTRID-2 (Python) | +0.003 [-0.011, +0.016] (n=40) |
| c8_b0 | 50% | BioNJ* | +0.016 [-0.007, +0.041] (n=20) |
| c8_b0.3 | 25% | Calibrated ASTRID-2 (Python) | +0.007 [-0.008, +0.022] (n=40) |
| c8_b0.3 | 25% | BioNJ* | -0.013 [-0.048, +0.024] (n=9) |
| c8_b0.3 | 50% | Calibrated ASTRID-2 (Python) | +0.002 [-0.015, +0.018] (n=40) |
| c8_b0.3 | 50% | BioNJ* | +0.009 [-0.009, +0.024] (n=10) |
| c8_b0.6 | 25% | Calibrated ASTRID-2 (Python) | -0.001 [-0.018, +0.015] (n=40) |
| c8_b0.6 | 25% | BioNJ* | -0.015 [-0.060, +0.012] (n=3) |
| c8_b0.6 | 50% | Calibrated ASTRID-2 (Python) | -0.015 [-0.029, -0.000] (n=40) |
| c8_b0.6 | 50% | BioNJ* | +0.015 [-0.031, +0.065] (n=3) |
| c4_b0_o0.02 | 25% | Calibrated ASTRID-2 (Python) | -0.015 [-0.031, +0.002] (n=40) |
| c4_b0_o0.02 | 25% | BioNJ* | +0.004 [-0.006, +0.016] (n=39) |
| c4_b0_o0.02 | 50% | Calibrated ASTRID-2 (Python) | -0.037 [-0.055, -0.019] (n=40) |
| c4_b0_o0.02 | 50% | BioNJ* | +0.002 [-0.010, +0.016] (n=38) |
| c4_b0_o0.05 | 25% | Calibrated ASTRID-2 (Python) | -0.025 [-0.038, -0.013] (n=40) |
| c4_b0_o0.05 | 25% | BioNJ* | -0.003 [-0.017, +0.012] (n=40) |
| c4_b0_o0.05 | 50% | Calibrated ASTRID-2 (Python) | -0.046 [-0.066, -0.025] (n=40) |
| c4_b0_o0.05 | 50% | BioNJ* | -0.006 [-0.021, +0.008] (n=40) |
| c4_b0_o0.1 | 25% | Calibrated ASTRID-2 (Python) | -0.040 [-0.061, -0.022] (n=40) |
| c4_b0_o0.1 | 25% | BioNJ* | -0.001 [-0.019, +0.015] (n=40) |
| c4_b0_o0.1 | 50% | Calibrated ASTRID-2 (Python) | -0.050 [-0.068, -0.032] (n=40) |
| c4_b0_o0.1 | 50% | BioNJ* | -0.013 [-0.032, +0.005] (n=40) |
| c8_b0_o0.02 | 25% | Calibrated ASTRID-2 (Python) | -0.002 [-0.013, +0.010] (n=40) |
| c8_b0_o0.02 | 25% | BioNJ* | +0.013 [-0.004, +0.029] (n=34) |
| c8_b0_o0.02 | 50% | Calibrated ASTRID-2 (Python) | -0.002 [-0.017, +0.012] (n=40) |
| c8_b0_o0.02 | 50% | BioNJ* | +0.040 [+0.019, +0.063] (n=32) |
| c8_b0_o0.05 | 25% | Calibrated ASTRID-2 (Python) | -0.002 [-0.023, +0.020] (n=40) |
| c8_b0_o0.05 | 25% | BioNJ* | +0.021 [+0.004, +0.039] (n=35) |
| c8_b0_o0.05 | 50% | Calibrated ASTRID-2 (Python) | -0.013 [-0.032, +0.007] (n=40) |
| c8_b0_o0.05 | 50% | BioNJ* | +0.002 [-0.023, +0.027] (n=30) |
| c8_b0_o0.1 | 25% | Calibrated ASTRID-2 (Python) | -0.023 [-0.043, -0.004] (n=40) |
| c8_b0_o0.1 | 25% | BioNJ* | -0.017 [-0.033, -0.001] (n=40) |
| c8_b0_o0.1 | 50% | Calibrated ASTRID-2 (Python) | -0.036 [-0.059, -0.011] (n=40) |
| c8_b0_o0.1 | 50% | BioNJ* | -0.017 [-0.032, -0.001] (n=39) |

## H1b on SimPhy


### Change in the ASTRID gap, condition minus unpruned (ASTRID = fixed ASTRID-2)

| Gap | Cond | Matrix | Mean diff [95% CI] |
|---|---|---|---|
| ASTRID − ASTRAL-III | c2_b0 | incomplete | +0.170 [+0.128, +0.212] (n=40) |
| ASTRID − ASTRAL-III | c2_b0.3 | incomplete | +0.170 [+0.130, +0.206] (n=40) |
| ASTRID − ASTRAL-III | c2_b0.6 | incomplete | +0.097 [+0.068, +0.129] (n=40) |
| ASTRID − ASTRAL-III | c4_b0 | incomplete | +0.249 [+0.209, +0.293] (n=40) |
| ASTRID − ASTRAL-III | c4_b0.3 | incomplete | +0.221 [+0.185, +0.256] (n=40) |
| ASTRID − ASTRAL-III | c4_b0.6 | incomplete | +0.140 [+0.117, +0.163] (n=40) |
| ASTRID − ASTRAL-III | c8_b0 | incomplete | +0.165 [+0.136, +0.195] (n=40) |
| ASTRID − ASTRAL-III | c8_b0.3 | incomplete | +0.116 [+0.085, +0.147] (n=40) |
| ASTRID − ASTRAL-III | c8_b0.6 | incomplete | +0.076 [+0.057, +0.093] (n=40) |
| ASTRID − ASTRAL-III | c4_b0_o0.02 | incomplete | +0.130 [+0.091, +0.169] (n=40) |
| ASTRID − ASTRAL-III | c4_b0_o0.05 | incomplete | -0.017 [-0.057, +0.024] (n=40) |
| ASTRID − ASTRAL-III | c4_b0_o0.1 | incomplete | -0.036 [-0.084, +0.012] (n=40) |
| ASTRID − ASTRAL-III | c8_b0_o0.02 | incomplete | +0.113 [+0.082, +0.144] (n=40) |
| ASTRID − ASTRAL-III | c8_b0_o0.05 | incomplete | +0.082 [+0.046, +0.115] (n=40) |
| ASTRID − ASTRAL-III | c8_b0_o0.1 | incomplete | +0.064 [+0.030, +0.099] (n=40) |
| ASTRID − ASTRAL-III | uniform40 | complete | +0.007 [-0.001, +0.017] (n=40) |
| ASTRID − ASTRAL-III | nute55 | complete | -0.014 [-0.027, -0.003] (n=40) |
| ASTRID − ASTRAL-III | nute95 | complete | -0.089 [-0.115, -0.065] (n=40) |
| ASTRID − ASTRAL-III | morel40 | complete | +0.012 [+0.002, +0.024] (n=40) |
| ASTRID − ASTRAL-III | u2 | complete | +0.003 [-0.007, +0.013] (n=40) |
| ASTRID − Asteroid | c2_b0 | incomplete | +0.092 [+0.057, +0.127] (n=40) |
| ASTRID − Asteroid | c2_b0.3 | incomplete | +0.172 [+0.136, +0.210] (n=40) |
| ASTRID − Asteroid | c2_b0.6 | incomplete | +0.100 [+0.071, +0.132] (n=40) |
| ASTRID − Asteroid | c4_b0 | incomplete | +0.008 [-0.020, +0.037] (n=40) |
| ASTRID − Asteroid | c4_b0.3 | incomplete | +0.071 [+0.035, +0.104] (n=40) |
| ASTRID − Asteroid | c4_b0.6 | incomplete | +0.140 [+0.115, +0.164] (n=40) |
| ASTRID − Asteroid | c8_b0 | incomplete | -0.099 [-0.132, -0.066] (n=40) |
| ASTRID − Asteroid | c8_b0.3 | incomplete | -0.021 [-0.053, +0.011] (n=40) |
| ASTRID − Asteroid | c8_b0.6 | incomplete | +0.057 [+0.037, +0.079] (n=40) |
| ASTRID − Asteroid | c4_b0_o0.02 | incomplete | +0.063 [+0.030, +0.095] (n=40) |
| ASTRID − Asteroid | c4_b0_o0.05 | incomplete | +0.088 [+0.061, +0.117] (n=40) |
| ASTRID − Asteroid | c4_b0_o0.1 | incomplete | +0.069 [+0.038, +0.102] (n=40) |
| ASTRID − Asteroid | c8_b0_o0.02 | incomplete | -0.035 [-0.076, +0.004] (n=40) |
| ASTRID − Asteroid | c8_b0_o0.05 | incomplete | +0.029 [+0.002, +0.057] (n=40) |
| ASTRID − Asteroid | c8_b0_o0.1 | incomplete | +0.133 [+0.109, +0.158] (n=40) |
| ASTRID − Asteroid | uniform40 | complete | +0.002 [-0.005, +0.010] (n=40) |
| ASTRID − Asteroid | nute55 | complete | -0.016 [-0.030, -0.006] (n=40) |
| ASTRID − Asteroid | nute95 | complete | -0.081 [-0.100, -0.064] (n=40) |
| ASTRID − Asteroid | morel40 | complete | +0.025 [+0.014, +0.039] (n=40) |
| ASTRID − Asteroid | u2 | complete | +0.008 [+0.000, +0.016] (n=40) |

### Pruned minus counterfactual matrix

| Cond | Method | Mean diff [95% CI] |
|---|---|---|
| c2_b0 | BioNJ* | +0.239 [+0.209, +0.268] (n=40) |
| c2_b0 | Calibrated fill-in | +0.030 [+0.011, +0.048] (n=40) |
| c2_b0.3 | BioNJ* | +0.219 [+0.193, +0.245] (n=40) |
| c2_b0.3 | Calibrated fill-in | +0.018 [+0.007, +0.029] (n=40) |
| c2_b0.6 | BioNJ* | +0.125 [+0.103, +0.147] (n=40) |
| c2_b0.6 | Calibrated fill-in | +0.043 [+0.024, +0.065] (n=40) |
| c4_b0 | BioNJ* | +0.275 [+0.242, +0.307] (n=36) |
| c4_b0 | Calibrated fill-in | +0.072 [+0.052, +0.092] (n=40) |
| c4_b0.3 | BioNJ* | +0.243 [+0.209, +0.275] (n=38) |
| c4_b0.3 | Calibrated fill-in | +0.075 [+0.058, +0.092] (n=40) |
| c4_b0.6 | BioNJ* | +0.134 [+0.105, +0.165] (n=37) |
| c4_b0.6 | Calibrated fill-in | +0.033 [+0.017, +0.049] (n=40) |
| c8_b0 | BioNJ* | +0.198 [+0.139, +0.261] (n=14) |
| c8_b0 | Calibrated fill-in | +0.073 [+0.059, +0.087] (n=40) |
| c8_b0.3 | BioNJ* | +0.018 [-0.007, +0.043] (n=4) |
| c8_b0.3 | Calibrated fill-in | +0.065 [+0.050, +0.081] (n=40) |
| c8_b0.6 | BioNJ* | +0.104 [+0.026, +0.194] (n=6) |
| c8_b0.6 | Calibrated fill-in | +0.037 [+0.024, +0.050] (n=40) |
| c4_b0_o0.02 | BioNJ* | +0.152 [+0.122, +0.182] (n=37) |
| c4_b0_o0.02 | Calibrated fill-in | +0.055 [+0.036, +0.074] (n=40) |
| c4_b0_o0.05 | BioNJ* | +0.049 [+0.010, +0.091] (n=40) |
| c4_b0_o0.05 | Calibrated fill-in | +0.020 [-0.004, +0.044] (n=40) |
| c4_b0_o0.1 | BioNJ* | +0.017 [-0.021, +0.052] (n=40) |
| c4_b0_o0.1 | Calibrated fill-in | -0.015 [-0.042, +0.011] (n=40) |
| c8_b0_o0.02 | BioNJ* | +0.098 [+0.054, +0.141] (n=26) |
| c8_b0_o0.02 | Calibrated fill-in | +0.062 [+0.045, +0.079] (n=40) |
| c8_b0_o0.05 | BioNJ* | +0.099 [+0.061, +0.141] (n=32) |
| c8_b0_o0.05 | Calibrated fill-in | +0.061 [+0.038, +0.086] (n=40) |
| c8_b0_o0.1 | BioNJ* | +0.096 [+0.064, +0.130] (n=40) |
| c8_b0_o0.1 | Calibrated fill-in | +0.050 [+0.023, +0.074] (n=40) |

## Old H3: connectivity (c, backbone b, locus sharing o)


### Paired differences by study-combination condition

| Comparison | Cond | Mean diff [95% CI] |
|---|---|---|
| Calibrated fill-in − Asteroid | c2_b0 | +0.062 [+0.026, +0.097] (n=40) |
| Calibrated fill-in − Asteroid | c2_b0.3 | +0.156 [+0.117, +0.195] (n=40) |
| Calibrated fill-in − Asteroid | c2_b0.6 | +0.091 [+0.064, +0.123] (n=40) |
| Calibrated fill-in − Asteroid | c4_b0 | -0.024 [-0.054, +0.005] (n=40) |
| Calibrated fill-in − Asteroid | c4_b0.3 | +0.070 [+0.039, +0.099] (n=40) |
| Calibrated fill-in − Asteroid | c4_b0.6 | +0.125 [+0.100, +0.148] (n=40) |
| Calibrated fill-in − Asteroid | c8_b0 | -0.075 [-0.106, -0.046] (n=40) |
| Calibrated fill-in − Asteroid | c8_b0.3 | -0.003 [-0.033, +0.027] (n=40) |
| Calibrated fill-in − Asteroid | c8_b0.6 | +0.045 [+0.020, +0.068] (n=40) |
| Calibrated fill-in − Asteroid | c4_b0_o0.02 | +0.031 [-0.001, +0.062] (n=40) |
| Calibrated fill-in − Asteroid | c4_b0_o0.05 | +0.082 [+0.054, +0.110] (n=40) |
| Calibrated fill-in − Asteroid | c4_b0_o0.1 | +0.064 [+0.035, +0.094] (n=40) |
| Calibrated fill-in − Asteroid | c8_b0_o0.02 | -0.041 [-0.080, -0.003] (n=40) |
| Calibrated fill-in − Asteroid | c8_b0_o0.05 | +0.003 [-0.024, +0.034] (n=40) |
| Calibrated fill-in − Asteroid | c8_b0_o0.1 | +0.086 [+0.061, +0.110] (n=40) |
| Two-stage − Asteroid | c2_b0 | -0.049 [-0.071, -0.028] (n=40) |
| Two-stage − Asteroid | c2_b0.3 | -0.008 [-0.030, +0.014] (n=40) |
| Two-stage − Asteroid | c2_b0.6 | -0.001 [-0.004, +0.000] (n=40) |
| Two-stage − Asteroid | c4_b0 | -0.192 [-0.226, -0.160] (n=40) |
| Two-stage − Asteroid | c4_b0.3 | -0.162 [-0.186, -0.138] (n=40) |
| Two-stage − Asteroid | c4_b0.6 | +0.004 [-0.008, +0.019] (n=40) |
| Two-stage − Asteroid | c8_b0 | -0.206 [-0.245, -0.171] (n=40) |
| Two-stage − Asteroid | c8_b0.3 | -0.162 [-0.185, -0.139] (n=40) |
| Two-stage − Asteroid | c8_b0.6 | -0.033 [-0.044, -0.023] (n=40) |
| Two-stage − Asteroid | c4_b0_o0.02 | -0.085 [-0.119, -0.053] (n=40) |
| Two-stage − Asteroid | c4_b0_o0.05 | -0.007 [-0.023, +0.010] (n=40) |
| Two-stage − Asteroid | c4_b0_o0.1 | +0.025 [+0.008, +0.045] (n=40) |
| Two-stage − Asteroid | c8_b0_o0.02 | -0.174 [-0.215, -0.133] (n=40) |
| Two-stage − Asteroid | c8_b0_o0.05 | -0.130 [-0.161, -0.098] (n=40) |
| Two-stage − Asteroid | c8_b0_o0.1 | -0.034 [-0.058, -0.011] (n=40) |
| Calibrated fill-in − ASTRAL-III | c2_b0 | +0.138 [+0.092, +0.184] (n=40) |
| Calibrated fill-in − ASTRAL-III | c2_b0.3 | +0.152 [+0.111, +0.193] (n=40) |
| Calibrated fill-in − ASTRAL-III | c2_b0.6 | +0.087 [+0.058, +0.120] (n=40) |
| Calibrated fill-in − ASTRAL-III | c4_b0 | +0.215 [+0.171, +0.255] (n=40) |
| Calibrated fill-in − ASTRAL-III | c4_b0.3 | +0.218 [+0.184, +0.251] (n=40) |
| Calibrated fill-in − ASTRAL-III | c4_b0.6 | +0.123 [+0.098, +0.145] (n=40) |
| Calibrated fill-in − ASTRAL-III | c8_b0 | +0.188 [+0.162, +0.213] (n=40) |
| Calibrated fill-in − ASTRAL-III | c8_b0.3 | +0.132 [+0.103, +0.159] (n=40) |
| Calibrated fill-in − ASTRAL-III | c8_b0.6 | +0.061 [+0.040, +0.081] (n=40) |
| Calibrated fill-in − ASTRAL-III | c4_b0_o0.02 | +0.097 [+0.063, +0.131] (n=40) |
| Calibrated fill-in − ASTRAL-III | c4_b0_o0.05 | -0.025 [-0.062, +0.011] (n=40) |
| Calibrated fill-in − ASTRAL-III | c4_b0_o0.1 | -0.043 [-0.083, -0.002] (n=40) |
| Calibrated fill-in − ASTRAL-III | c8_b0_o0.02 | +0.106 [+0.071, +0.139] (n=40) |
| Calibrated fill-in − ASTRAL-III | c8_b0_o0.05 | +0.055 [+0.017, +0.092] (n=40) |
| Calibrated fill-in − ASTRAL-III | c8_b0_o0.1 | +0.016 [-0.021, +0.054] (n=40) |
| Two-stage − ASTRAL-III | c2_b0 | +0.027 [-0.000, +0.057] (n=40) |
| Two-stage − ASTRAL-III | c2_b0.3 | -0.012 [-0.031, +0.008] (n=40) |
| Two-stage − ASTRAL-III | c2_b0.6 | -0.006 [-0.016, +0.003] (n=40) |
| Two-stage − ASTRAL-III | c4_b0 | +0.046 [+0.001, +0.088] (n=40) |
| Two-stage − ASTRAL-III | c4_b0.3 | -0.014 [-0.034, +0.008] (n=40) |
| Two-stage − ASTRAL-III | c4_b0.6 | +0.003 [-0.013, +0.020] (n=40) |
| Two-stage − ASTRAL-III | c8_b0 | +0.057 [+0.024, +0.090] (n=40) |
| Two-stage − ASTRAL-III | c8_b0.3 | -0.027 [-0.042, -0.012] (n=40) |
| Two-stage − ASTRAL-III | c8_b0.6 | -0.016 [-0.032, -0.003] (n=40) |
| Two-stage − ASTRAL-III | c4_b0_o0.02 | -0.020 [-0.051, +0.013] (n=40) |
| Two-stage − ASTRAL-III | c4_b0_o0.05 | -0.113 [-0.146, -0.080] (n=40) |
| Two-stage − ASTRAL-III | c4_b0_o0.1 | -0.082 [-0.114, -0.048] (n=40) |
| Two-stage − ASTRAL-III | c8_b0_o0.02 | -0.027 [-0.056, -0.000] (n=40) |
| Two-stage − ASTRAL-III | c8_b0_o0.05 | -0.079 [-0.107, -0.051] (n=40) |
| Two-stage − ASTRAL-III | c8_b0_o0.1 | -0.105 [-0.131, -0.078] (n=40) |

## H2 and H3 on SimPhy


### Paired differences on SimPhy study-combination data

| Comparison | Subset | Mean diff [95% CI] |
|---|---|---|
| Calibrated fill-in − ASTRID-2 fixed | all | -0.013 [-0.017, -0.009] (n=600) |
| Calibrated fill-in − ASTRID-2 fixed | high | -0.018 [-0.024, -0.012] (n=300) |
| Calibrated fill-in − ASTRID-2 fixed | mod | -0.008 [-0.013, -0.004] (n=300) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | all | +0.013 [+0.007, +0.019] (n=600) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | high | -0.001 [-0.008, +0.008] (n=300) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | mod | +0.027 [+0.018, +0.036] (n=300) |
| Calibrated fill-in − NJ* | all | -0.037 [-0.044, -0.029] (n=515) |
| Calibrated fill-in − NJ* | high | -0.043 [-0.054, -0.032] (n=267) |
| Calibrated fill-in − NJ* | mod | -0.030 [-0.041, -0.019] (n=248) |
| Calibrated fill-in − BioNJ* | all | -0.046 [-0.054, -0.038] (n=508) |
| Calibrated fill-in − BioNJ* | high | -0.056 [-0.068, -0.045] (n=264) |
| Calibrated fill-in − BioNJ* | mod | -0.035 [-0.046, -0.024] (n=244) |
| Calibrated fill-in − MVR* | all | -0.027 [-0.035, -0.020] (n=512) |
| Calibrated fill-in − MVR* | high | -0.026 [-0.036, -0.016] (n=274) |
| Calibrated fill-in − MVR* | mod | -0.030 [-0.040, -0.019] (n=238) |
| Two-stage − Calibrated fill-in | all | -0.126 [-0.134, -0.117] (n=600) |
| Two-stage − Calibrated fill-in | high | -0.101 [-0.113, -0.089] (n=300) |
| Two-stage − Calibrated fill-in | mod | -0.151 [-0.162, -0.140] (n=300) |
| Two-stage − Asteroid | all | -0.081 [-0.090, -0.072] (n=600) |
| Two-stage − Asteroid | high | -0.056 [-0.067, -0.045] (n=300) |
| Two-stage − Asteroid | mod | -0.106 [-0.121, -0.092] (n=300) |
| Two-stage − NJ* | all | -0.162 [-0.172, -0.152] (n=515) |
| Two-stage − NJ* | high | -0.143 [-0.156, -0.130] (n=267) |
| Two-stage − NJ* | mod | -0.183 [-0.196, -0.169] (n=248) |
| Two-stage − BioNJ* | all | -0.172 [-0.181, -0.163] (n=508) |
| Two-stage − BioNJ* | high | -0.155 [-0.168, -0.143] (n=264) |
| Two-stage − BioNJ* | mod | -0.189 [-0.202, -0.175] (n=244) |
| Two-stage − MVR* | all | -0.151 [-0.161, -0.142] (n=512) |
| Two-stage − MVR* | high | -0.125 [-0.137, -0.113] (n=274) |
| Two-stage − MVR* | mod | -0.182 [-0.196, -0.170] (n=238) |
| Two-stage − ASTRAL-III | all | -0.025 [-0.033, -0.016] (n=600) |
| Two-stage − ASTRAL-III | high | -0.031 [-0.043, -0.019] (n=300) |
| Two-stage − ASTRAL-III | mod | -0.018 [-0.029, -0.007] (n=300) |

## Extra methods


### Extra methods on study-combination data: mean error, failures, and paired difference to a reference

| Dataset | Method | Mean | Failures | Minus | Mean diff [95% CI] |
|---|---|---|---|---|---|
| njm | TREE-QMC | 0.282 | 0/120 | Calibrated fill-in | -0.065 [-0.088, -0.044] (n=120) |
| njm | TREE-QMC | 0.282 | 0/120 | Two-stage | +0.059 [+0.036, +0.082] (n=120) |
| njm | TREE-QMC | 0.282 | 0/120 | ASTRAL-III | +0.117 [+0.094, +0.141] (n=120) |
| njm | Quartet method (full) | 0.405 | 0/120 | Calibrated fill-in | +0.058 [+0.038, +0.077] (n=120) |
| njm | Quartet method (full) | 0.405 | 0/120 | Two-stage | +0.182 [+0.158, +0.206] (n=120) |
| njm | Quartet method (full) | 0.405 | 0/120 | ASTRAL-III | +0.240 [+0.215, +0.265] (n=120) |
| njm | Quartet method (partial) | 0.439 | 0/120 | Calibrated fill-in | +0.092 [+0.071, +0.113] (n=120) |
| njm | Quartet method (partial) | 0.439 | 0/120 | Two-stage | +0.216 [+0.191, +0.241] (n=120) |
| njm | Quartet method (partial) | 0.439 | 0/120 | ASTRAL-III | +0.274 [+0.250, +0.298] (n=120) |
| njm | SDM + MVR* | 0.200 | 113/120 | Calibrated fill-in | -0.054 [-0.125, +0.032] (n=7) |
| njm | SDM + MVR* | 0.200 | 113/120 | Two-stage | +0.038 [-0.024, +0.123] (n=7) |
| njm | SDM + MVR* | 0.200 | 113/120 | ASTRAL-III | +0.016 [-0.036, +0.090] (n=7) |
| njm | SDM + BioNJ* | 0.186 | 113/120 | Calibrated fill-in | -0.069 [-0.136, +0.002] (n=7) |
| njm | SDM + BioNJ* | 0.186 | 113/120 | Two-stage | +0.024 [-0.033, +0.091] (n=7) |
| njm | SDM + BioNJ* | 0.186 | 113/120 | ASTRAL-III | +0.002 [-0.041, +0.055] (n=7) |
| njm | Four-point + FastME | - | 120/120 | Calibrated fill-in | - |
| njm | Four-point + FastME | - | 120/120 | Two-stage | - |
| njm | Four-point + FastME | - | 120/120 | ASTRAL-III | - |
| njm | MVR* (D²/N) | 0.368 | 16/120 | Calibrated fill-in | +0.016 [-0.002, +0.035] (n=104) |
| njm | MVR* (D²/N) | 0.368 | 16/120 | Two-stage | +0.142 [+0.120, +0.165] (n=104) |
| njm | MVR* (D²/N) | 0.368 | 16/120 | ASTRAL-III | +0.202 [+0.183, +0.221] (n=104) |
| njm | MVR* (empirical var) | 0.371 | 10/120 | Calibrated fill-in | +0.022 [+0.004, +0.040] (n=110) |
| njm | MVR* (empirical var) | 0.371 | 10/120 | Two-stage | +0.148 [+0.124, +0.172] (n=110) |
| njm | MVR* (empirical var) | 0.371 | 10/120 | ASTRAL-III | +0.206 [+0.187, +0.227] (n=110) |
| nute | TREE-QMC | 0.207 | 0/80 | Calibrated fill-in | -0.062 [-0.087, -0.038] (n=80) |
| nute | TREE-QMC | 0.207 | 0/80 | Two-stage | +0.067 [+0.046, +0.090] (n=80) |
| nute | TREE-QMC | 0.207 | 0/80 | ASTRAL-III | +0.067 [+0.046, +0.088] (n=80) |
| nute | Quartet method (full) | 0.278 | 0/80 | Calibrated fill-in | +0.009 [-0.010, +0.029] (n=80) |
| nute | Quartet method (full) | 0.278 | 0/80 | Two-stage | +0.139 [+0.116, +0.162] (n=80) |
| nute | Quartet method (full) | 0.278 | 0/80 | ASTRAL-III | +0.139 [+0.118, +0.160] (n=80) |
| nute | Quartet method (partial) | 0.267 | 0/80 | Calibrated fill-in | -0.002 [-0.019, +0.015] (n=80) |
| nute | Quartet method (partial) | 0.267 | 0/80 | Two-stage | +0.127 [+0.105, +0.150] (n=80) |
| nute | Quartet method (partial) | 0.267 | 0/80 | ASTRAL-III | +0.127 [+0.107, +0.147] (n=80) |
| nute | SDM + MVR* | 0.130 | 30/80 | Calibrated fill-in | -0.127 [-0.155, -0.100] (n=50) |
| nute | SDM + MVR* | 0.130 | 30/80 | Two-stage | -0.015 [-0.037, +0.007] (n=50) |
| nute | SDM + MVR* | 0.130 | 30/80 | ASTRAL-III | -0.005 [-0.023, +0.013] (n=50) |
| nute | SDM + BioNJ* | 0.137 | 30/80 | Calibrated fill-in | -0.120 [-0.147, -0.093] (n=50) |
| nute | SDM + BioNJ* | 0.137 | 30/80 | Two-stage | -0.008 [-0.030, +0.014] (n=50) |
| nute | SDM + BioNJ* | 0.137 | 30/80 | ASTRAL-III | +0.002 [-0.017, +0.023] (n=50) |
| nute | Four-point + FastME | 0.530 | 66/80 | Calibrated fill-in | +0.146 [+0.096, +0.195] (n=14) |
| nute | Four-point + FastME | 0.530 | 66/80 | Two-stage | +0.264 [+0.200, +0.323] (n=14) |
| nute | Four-point + FastME | 0.530 | 66/80 | ASTRAL-III | +0.262 [+0.204, +0.324] (n=14) |
| nute | MVR* (D²/N) | 0.327 | 0/80 | Calibrated fill-in | +0.058 [+0.043, +0.074] (n=80) |
| nute | MVR* (D²/N) | 0.327 | 0/80 | Two-stage | +0.188 [+0.166, +0.210] (n=80) |
| nute | MVR* (D²/N) | 0.327 | 0/80 | ASTRAL-III | +0.188 [+0.167, +0.210] (n=80) |
| nute | MVR* (empirical var) | 0.326 | 0/80 | Calibrated fill-in | +0.057 [+0.042, +0.073] (n=80) |
| nute | MVR* (empirical var) | 0.326 | 0/80 | Two-stage | +0.186 [+0.164, +0.210] (n=80) |
| nute | MVR* (empirical var) | 0.326 | 0/80 | ASTRAL-III | +0.186 [+0.165, +0.209] (n=80) |
| onekp | TREE-QMC | 0.133 | 0/30 | Calibrated fill-in | -0.067 [-0.093, -0.040] (n=30) |
| onekp | TREE-QMC | 0.133 | 0/30 | Two-stage | +0.007 [-0.021, +0.039] (n=30) |
| onekp | TREE-QMC | 0.133 | 0/30 | ASTRAL-III | +0.022 [+0.001, +0.047] (n=30) |
| onekp | Quartet method (full) | 0.209 | 0/30 | Calibrated fill-in | +0.009 [-0.023, +0.041] (n=30) |
| onekp | Quartet method (full) | 0.209 | 0/30 | Two-stage | +0.083 [+0.047, +0.121] (n=30) |
| onekp | Quartet method (full) | 0.209 | 0/30 | ASTRAL-III | +0.098 [+0.062, +0.134] (n=30) |
| onekp | Quartet method (partial) | 0.222 | 0/30 | Calibrated fill-in | +0.022 [-0.010, +0.054] (n=30) |
| onekp | Quartet method (partial) | 0.222 | 0/30 | Two-stage | +0.096 [+0.063, +0.129] (n=30) |
| onekp | Quartet method (partial) | 0.222 | 0/30 | ASTRAL-III | +0.111 [+0.075, +0.147] (n=30) |
| onekp | SDM + MVR* | - | 30/30 | Calibrated fill-in | - |
| onekp | SDM + MVR* | - | 30/30 | Two-stage | - |
| onekp | SDM + MVR* | - | 30/30 | ASTRAL-III | - |
| onekp | SDM + BioNJ* | - | 30/30 | Calibrated fill-in | - |
| onekp | SDM + BioNJ* | - | 30/30 | Two-stage | - |
| onekp | SDM + BioNJ* | - | 30/30 | ASTRAL-III | - |
| onekp | Four-point + FastME | - | 30/30 | Calibrated fill-in | - |
| onekp | Four-point + FastME | - | 30/30 | Two-stage | - |
| onekp | Four-point + FastME | - | 30/30 | ASTRAL-III | - |
| onekp | MVR* (D²/N) | 0.172 | 7/30 | Calibrated fill-in | +0.007 [-0.025, +0.040] (n=23) |
| onekp | MVR* (D²/N) | 0.172 | 7/30 | Two-stage | +0.074 [+0.038, +0.107] (n=23) |
| onekp | MVR* (D²/N) | 0.172 | 7/30 | ASTRAL-III | +0.090 [+0.054, +0.126] (n=23) |
| onekp | MVR* (empirical var) | 0.196 | 5/30 | Calibrated fill-in | +0.002 [-0.026, +0.032] (n=25) |
| onekp | MVR* (empirical var) | 0.196 | 5/30 | Two-stage | +0.081 [+0.049, +0.114] (n=25) |
| onekp | MVR* (empirical var) | 0.196 | 5/30 | ASTRAL-III | +0.096 [+0.061, +0.130] (n=25) |
| simphy | TREE-QMC | 0.201 | 0/600 | Calibrated fill-in | -0.069 [-0.079, -0.059] (n=600) |
| simphy | TREE-QMC | 0.201 | 0/600 | Two-stage | +0.057 [+0.049, +0.065] (n=600) |
| simphy | TREE-QMC | 0.201 | 0/600 | ASTRAL-III | +0.033 [+0.024, +0.041] (n=600) |
| simphy | Quartet method (full) | 0.320 | 0/600 | Calibrated fill-in | +0.050 [+0.041, +0.060] (n=600) |
| simphy | Quartet method (full) | 0.320 | 0/600 | Two-stage | +0.176 [+0.165, +0.188] (n=600) |
| simphy | Quartet method (full) | 0.320 | 0/600 | ASTRAL-III | +0.152 [+0.139, +0.165] (n=600) |
| simphy | Quartet method (partial) | 0.314 | 0/600 | Calibrated fill-in | +0.044 [+0.036, +0.053] (n=600) |
| simphy | Quartet method (partial) | 0.314 | 0/600 | Two-stage | +0.170 [+0.159, +0.181] (n=600) |
| simphy | Quartet method (partial) | 0.314 | 0/600 | ASTRAL-III | +0.146 [+0.133, +0.159] (n=600) |
| simphy | SDM + MVR* | 0.127 | 400/600 | Calibrated fill-in | -0.079 [-0.095, -0.061] (n=200) |
| simphy | SDM + MVR* | 0.127 | 400/600 | Two-stage | +0.045 [+0.034, +0.058] (n=200) |
| simphy | SDM + MVR* | 0.127 | 400/600 | ASTRAL-III | +0.025 [+0.015, +0.035] (n=200) |
| simphy | SDM + BioNJ* | 0.138 | 405/600 | Calibrated fill-in | -0.068 [-0.086, -0.049] (n=195) |
| simphy | SDM + BioNJ* | 0.138 | 405/600 | Two-stage | +0.055 [+0.043, +0.069] (n=195) |
| simphy | SDM + BioNJ* | 0.138 | 405/600 | ASTRAL-III | +0.036 [+0.025, +0.048] (n=195) |
| simphy | Four-point + FastME | 0.218 | 597/600 | Calibrated fill-in | +0.004 [+0.000, +0.011] (n=3) |
| simphy | Four-point + FastME | 0.218 | 597/600 | Two-stage | +0.047 [-0.045, +0.168] (n=3) |
| simphy | Four-point + FastME | 0.218 | 597/600 | ASTRAL-III | +0.102 [+0.069, +0.148] (n=3) |
| simphy | MVR* (D²/N) | 0.334 | 96/600 | Calibrated fill-in | +0.059 [+0.050, +0.067] (n=504) |
| simphy | MVR* (D²/N) | 0.334 | 96/600 | Two-stage | +0.183 [+0.174, +0.192] (n=504) |
| simphy | MVR* (D²/N) | 0.334 | 96/600 | ASTRAL-III | +0.154 [+0.144, +0.164] (n=504) |
| simphy | MVR* (empirical var) | 0.311 | 86/600 | Calibrated fill-in | +0.033 [+0.026, +0.040] (n=514) |
| simphy | MVR* (empirical var) | 0.311 | 86/600 | Two-stage | +0.160 [+0.151, +0.169] (n=514) |
| simphy | MVR* (empirical var) | 0.311 | 86/600 | ASTRAL-III | +0.133 [+0.122, +0.144] (n=514) |

## Concatenation on SimPhy


### Concatenation minus summary methods, same replicate and condition

| Method | Cond | Minus | Mean diff [95% CI] |
|---|---|---|---|
| Concatenation (FastTree) | full | ASTRAL-III (estimated gene trees) | +0.036 [+0.011, +0.067] (n=20) |
| Concatenation (FastTree) | full | Two-stage (estimated gene trees) | +0.033 [+0.011, +0.060] (n=20) |
| Concatenation (FastTree) | c2_b0 | ASTRAL-III (estimated gene trees) | +0.031 [-0.017, +0.077] (n=20) |
| Concatenation (FastTree) | c2_b0 | Two-stage (estimated gene trees) | +0.008 [-0.054, +0.067] (n=20) |
| Concatenation (FastTree) | c2_b0.3 | ASTRAL-III (estimated gene trees) | +0.040 [+0.014, +0.067] (n=20) |
| Concatenation (FastTree) | c2_b0.3 | Two-stage (estimated gene trees) | +0.043 [+0.008, +0.082] (n=20) |
| Concatenation (FastTree) | c2_b0.6 | ASTRAL-III (estimated gene trees) | +0.049 [+0.024, +0.081] (n=20) |
| Concatenation (FastTree) | c2_b0.6 | Two-stage (estimated gene trees) | +0.060 [+0.029, +0.103] (n=20) |
| Concatenation (FastTree) | c4_b0 | ASTRAL-III (estimated gene trees) | -0.018 [-0.089, +0.051] (n=20) |
| Concatenation (FastTree) | c4_b0 | Two-stage (estimated gene trees) | -0.053 [-0.117, +0.007] (n=20) |
| Concatenation (FastTree) | c4_b0.3 | ASTRAL-III (estimated gene trees) | +0.043 [+0.003, +0.087] (n=20) |
| Concatenation (FastTree) | c4_b0.3 | Two-stage (estimated gene trees) | +0.054 [+0.011, +0.102] (n=20) |
| Concatenation (FastTree) | c4_b0.6 | ASTRAL-III (estimated gene trees) | +0.056 [+0.012, +0.102] (n=20) |
| Concatenation (FastTree) | c4_b0.6 | Two-stage (estimated gene trees) | +0.065 [+0.026, +0.107] (n=20) |
| Concatenation (FastTree) | c8_b0 | ASTRAL-III (estimated gene trees) | +0.002 [-0.041, +0.048] (n=20) |
| Concatenation (FastTree) | c8_b0 | Two-stage (estimated gene trees) | -0.060 [-0.104, -0.016] (n=20) |
| Concatenation (FastTree) | c8_b0.3 | ASTRAL-III (estimated gene trees) | +0.012 [-0.013, +0.040] (n=20) |
| Concatenation (FastTree) | c8_b0.3 | Two-stage (estimated gene trees) | +0.045 [+0.006, +0.085] (n=20) |
| Concatenation (FastTree) | c8_b0.6 | ASTRAL-III (estimated gene trees) | +0.053 [+0.015, +0.097] (n=20) |
| Concatenation (FastTree) | c8_b0.6 | Two-stage (estimated gene trees) | +0.072 [+0.031, +0.116] (n=20) |
| Concatenation (FastTree) | c4_b0_o0.02 | ASTRAL-III (estimated gene trees) | -0.027 [-0.079, +0.025] (n=20) |
| Concatenation (FastTree) | c4_b0_o0.02 | Two-stage (estimated gene trees) | -0.004 [-0.058, +0.046] (n=20) |
| Concatenation (FastTree) | c4_b0_o0.05 | ASTRAL-III (estimated gene trees) | -0.032 [-0.080, +0.016] (n=20) |
| Concatenation (FastTree) | c4_b0_o0.05 | Two-stage (estimated gene trees) | +0.100 [+0.061, +0.140] (n=20) |
| Concatenation (FastTree) | c4_b0_o0.1 | ASTRAL-III (estimated gene trees) | -0.014 [-0.055, +0.031] (n=20) |
| Concatenation (FastTree) | c4_b0_o0.1 | Two-stage (estimated gene trees) | +0.071 [+0.028, +0.112] (n=20) |
| Concatenation (FastTree) | c8_b0_o0.02 | ASTRAL-III (estimated gene trees) | -0.048 [-0.080, -0.014] (n=20) |
| Concatenation (FastTree) | c8_b0_o0.02 | Two-stage (estimated gene trees) | -0.038 [-0.077, +0.003] (n=20) |
| Concatenation (FastTree) | c8_b0_o0.05 | ASTRAL-III (estimated gene trees) | +0.009 [-0.048, +0.068] (n=20) |
| Concatenation (FastTree) | c8_b0_o0.05 | Two-stage (estimated gene trees) | +0.073 [+0.014, +0.124] (n=20) |
| Concatenation (FastTree) | c8_b0_o0.1 | ASTRAL-III (estimated gene trees) | -0.018 [-0.071, +0.039] (n=20) |
| Concatenation (FastTree) | c8_b0_o0.1 | Two-stage (estimated gene trees) | +0.089 [+0.042, +0.135] (n=20) |
| Concatenation (FastTree) | uniform40 | ASTRAL-III (estimated gene trees) | +0.059 [+0.023, +0.101] (n=20) |
| Concatenation (FastTree) | uniform40 | Two-stage (estimated gene trees) | +0.052 [+0.018, +0.092] (n=20) |
| Concatenation (FastTree) | nute55 | ASTRAL-III (estimated gene trees) | +0.040 [+0.012, +0.072] (n=20) |
| Concatenation (FastTree) | nute55 | Two-stage (estimated gene trees) | +0.043 [+0.017, +0.079] (n=20) |
| Concatenation (FastTree) | nute95 | ASTRAL-III (estimated gene trees) | +0.072 [+0.041, +0.102] (n=20) |
| Concatenation (FastTree) | nute95 | Two-stage (estimated gene trees) | +0.098 [+0.058, +0.139] (n=20) |
| Concatenation (FastTree) | morel40 | ASTRAL-III (estimated gene trees) | +0.052 [+0.023, +0.092] (n=20) |
| Concatenation (FastTree) | morel40 | Two-stage (estimated gene trees) | +0.067 [+0.034, +0.108] (n=20) |
| Concatenation (FastTree) | u2 | ASTRAL-III (estimated gene trees) | +0.044 [+0.019, +0.074] (n=20) |
| Concatenation (FastTree) | u2 | Two-stage (estimated gene trees) | +0.047 [+0.019, +0.080] (n=20) |
| Concatenation (FastTree) | all study-combination | ASTRAL-III | +0.009 [-0.004, +0.021] (n=300) |
| Concatenation (FastTree) | all study-combination | Two-stage | +0.035 [+0.021, +0.048] (n=300) |
| Concatenation (FastTree) | all | ASTRAL-III | +0.021 [+0.012, +0.031] (n=420) |
| Concatenation (FastTree) | all | Two-stage | +0.041 [+0.031, +0.051] (n=420) |
| Concatenation (IQ-TREE 2) | all study-combination | ASTRAL-III | -0.060 [-0.093, -0.029] (n=30) |
| Concatenation (IQ-TREE 2) | all study-combination | Two-stage | -0.037 [-0.075, -0.003] (n=30) |
| Concatenation (IQ-TREE 2) | all study-combination | Concatenation (FastTree) | -0.090 [-0.136, -0.050] (n=30) |
| Concatenation (IQ-TREE 2) | all | ASTRAL-III | -0.026 [-0.055, +0.005] (n=42) |
| Concatenation (IQ-TREE 2) | all | Two-stage | -0.009 [-0.042, +0.019] (n=42) |
| Concatenation (IQ-TREE 2) | all | Concatenation (FastTree) | -0.071 [-0.107, -0.037] (n=42) |
