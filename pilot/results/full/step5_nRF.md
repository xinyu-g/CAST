# Step 5 extended experiments: nRF

1321 runs: njm 200, nute 240, onekp 41, simphy 840

### SimPhy: mean error by condition (both ILS levels and gene-tree kinds; F = failures)

| Cond | n | Missing | ASTRAL-III | Asteroid | Two-stage | Calibrated fill-in | Calibrated ASTRID-2 (Python) | ASTRID-2 fixed | BioNJ* | TREE-QMC | Quartet method (full) | Quartet method (partial) | SDM + MVR* | SDM + BioNJ* | Four-point + FastME | MVR* (D²/N) | MVR* (empirical var) | Concatenation (FastTree) | Concatenation (IQ-TREE 2) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| full | 40 | 0.00 | 0.051 | 0.057 | 0.057 | 0.058 | 0.058 | 0.057 | 0.056 | 0.051 | 0.058 | 0.058 | - | - | 0.057 | 0.056 | 0.057 | 0.102 | 0.124 |
| c2_b0 | 40 | 0.31 | 0.112 | 0.222 | 0.134 | 0.213 | 0.208 | 0.281 | 0.238 | 0.154 | 0.221 | 0.231 | 0.185 (32F) | 0.192 (32F) | - | 0.247 | 0.245 | 0.182 | 0.217 |
| c2_b0.3 | 40 | 0.29 | 0.100 | 0.120 | 0.104 | 0.200 | 0.184 | 0.243 | 0.213 | 0.152 | 0.244 | 0.238 | 0.150 | 0.147 | - | 0.219 | 0.227 | 0.157 | 0.175 |
| c2_b0.6 | 40 | 0.20 | 0.090 | 0.094 | 0.094 | 0.140 | 0.133 | 0.166 | 0.173 | 0.107 | 0.186 | 0.171 | 0.131 | 0.133 | - | 0.183 | 0.182 | 0.160 | 0.185 |
| c4_b0 | 40 | 0.64 | 0.205 | 0.491 | 0.214 | 0.312 | 0.328 | 0.424 | 0.325 | 0.297 | 0.385 | 0.390 | 0.402 (39F) | - | - | 0.325 | 0.333 | 0.249 | 0.232 |
| c4_b0.3 | 40 | 0.59 | 0.167 | 0.366 | 0.153 | 0.293 | 0.304 | 0.355 | 0.329 (2F) | 0.258 | 0.437 | 0.393 | 0.300 (24F) | 0.284 (24F) | - | 0.335 (4F) | 0.339 (3F) | 0.228 | 0.253 |
| c4_b0.6 | 40 | 0.41 | 0.139 | 0.150 | 0.130 | 0.212 | 0.207 | 0.248 | 0.372 (3F) | 0.179 | 0.288 | 0.251 | 0.278 (8F) | 0.289 (8F) | - | 0.362 (1F) | 0.371 (1F) | 0.204 | 0.196 |
| c8_b0 | 40 | 0.80 | 0.298 | 0.638 | 0.306 | 0.409 | 0.449 | 0.467 | 0.513 (14F) | 0.480 | 0.533 | 0.550 | - | - | - | 0.517 (20F) | 0.504 (9F) | 0.308 | 0.320 |
| c8_b0.3 | 40 | 0.75 | 0.271 | 0.484 | 0.221 | 0.364 | 0.385 | 0.419 | 0.544 (33F) | 0.409 | 0.573 | 0.442 | 0.484 (32F) | 0.513 (32F) | - | 0.580 (33F) | 0.565 (31F) | 0.283 | 0.242 |
| c8_b0.6 | 40 | 0.53 | 0.196 | 0.244 | 0.169 | 0.280 | 0.273 | 0.312 | 0.669 (32F) | 0.255 | 0.426 | 0.307 | 0.506 (17F) | 0.520 (21F) | - | 0.669 (26F) | 0.671 (31F) | 0.247 | 0.278 |
| c4_b0_o0.02 | 40 | 0.44 | 0.284 | 0.368 | 0.244 | 0.337 | 0.330 | 0.414 | 0.395 | 0.269 | 0.350 | 0.377 | 0.609 (38F) | 0.598 (38F) | - | 0.397 | 0.396 | 0.329 | 0.315 |
| c4_b0_o0.05 | 40 | 0.15 | 0.295 | 0.226 | 0.225 | 0.302 | 0.294 | 0.331 | 0.372 | 0.243 | 0.291 | 0.293 | 0.534 (30F) | 0.539 (30F) | - | 0.432 | 0.372 | 0.373 | 0.268 |
| c4_b0_o0.1 | 40 | 0.07 | 0.267 | 0.193 | 0.210 | 0.263 | 0.261 | 0.283 | 0.324 | 0.195 | 0.255 | 0.255 | 0.490 (26F) | 0.510 (26F) | 0.258 (37F) | 0.394 | 0.325 | 0.328 | 0.253 |
| c8_b0_o0.02 | 40 | 0.72 | 0.352 | 0.573 | 0.316 | 0.415 | 0.452 | 0.485 | 0.486 (5F) | 0.435 | 0.537 | 0.535 | - | - | - | 0.490 (10F) | 0.499 (7F) | 0.386 | 0.381 |
| c8_b0_o0.05 | 40 | 0.59 | 0.387 | 0.484 | 0.319 | 0.421 | 0.436 | 0.500 | 0.517 (3F) | 0.420 | 0.522 | 0.508 | 0.691 (38F) | 0.701 (38F) | - | 0.504 (2F) | 0.527 (3F) | 0.450 | 0.382 |
| c8_b0_o0.1 | 40 | 0.46 | 0.401 | 0.381 | 0.309 | 0.419 | 0.426 | 0.496 | 0.502 | 0.358 | 0.511 | 0.495 | 0.551 (36F) | 0.546 (36F) | - | 0.500 | 0.515 (1F) | 0.462 | 0.351 |
| uniform40 | 40 | 0.00 | 0.086 | 0.097 | 0.097 | 0.096 | 0.096 | 0.096 | 0.095 | 0.078 | 0.101 | 0.101 | - | - | 0.095 | 0.096 | 0.096 | 0.154 | 0.144 |
| nute55 | 40 | 0.00 | 0.067 | 0.075 | 0.074 | 0.065 | 0.065 | 0.063 | 0.060 | 0.068 | 0.062 | 0.062 | - | - | 0.063 | 0.060 | 0.061 | 0.138 | 0.150 |
| nute95 | 40 | 0.00 | 0.184 | 0.160 | 0.156 | 0.100 | 0.100 | 0.099 | 0.097 | 0.150 | 0.107 | 0.107 | - | - | 0.099 | 0.102 | 0.104 | 0.249 | 0.242 |
| morel40 | 40 | 0.00 | 0.088 | 0.095 | 0.096 | 0.107 | 0.107 | 0.106 | 0.105 | 0.079 | 0.103 | 0.103 | - | - | 0.107 | 0.101 | 0.102 | 0.170 | 0.165 |
| u2 | 40 | 0.00 | 0.111 | 0.117 | 0.117 | 0.132 | 0.132 | 0.132 | 0.132 | 0.104 | 0.135 | 0.135 | - | - | 0.131 | 0.127 | 0.127 | 0.181 | 0.221 |

## H1a on SimPhy


### Error minus the unpruned error, same replicate

| Cond | Method | Mean diff [95% CI] |
|---|---|---|
| c2_b0 | ASTRAL-III | +0.061 [+0.048, +0.074] (n=40) |
| c2_b0 | Two-stage | +0.077 [+0.062, +0.090] (n=40) |
| c2_b0 | Calibrated fill-in | +0.155 [+0.133, +0.175] (n=40) |
| c2_b0 | ASTRID-2 fixed | +0.224 [+0.197, +0.251] (n=40) |
| c2_b0 | Asteroid | +0.164 [+0.141, +0.190] (n=40) |
| c2_b0.3 | ASTRAL-III | +0.049 [+0.037, +0.062] (n=40) |
| c2_b0.3 | Two-stage | +0.047 [+0.033, +0.063] (n=40) |
| c2_b0.3 | Calibrated fill-in | +0.142 [+0.119, +0.167] (n=40) |
| c2_b0.3 | ASTRID-2 fixed | +0.186 [+0.153, +0.221] (n=40) |
| c2_b0.3 | Asteroid | +0.063 [+0.046, +0.080] (n=40) |
| c2_b0.6 | ASTRAL-III | +0.039 [+0.028, +0.051] (n=40) |
| c2_b0.6 | Two-stage | +0.037 [+0.026, +0.049] (n=40) |
| c2_b0.6 | Calibrated fill-in | +0.082 [+0.065, +0.098] (n=40) |
| c2_b0.6 | ASTRID-2 fixed | +0.109 [+0.091, +0.129] (n=40) |
| c2_b0.6 | Asteroid | +0.036 [+0.026, +0.048] (n=40) |
| c4_b0 | ASTRAL-III | +0.154 [+0.132, +0.176] (n=40) |
| c4_b0 | Two-stage | +0.157 [+0.137, +0.182] (n=40) |
| c4_b0 | Calibrated fill-in | +0.254 [+0.230, +0.281] (n=40) |
| c4_b0 | ASTRID-2 fixed | +0.367 [+0.329, +0.408] (n=40) |
| c4_b0 | Asteroid | +0.434 [+0.412, +0.455] (n=40) |
| c4_b0.3 | ASTRAL-III | +0.115 [+0.096, +0.135] (n=40) |
| c4_b0.3 | Two-stage | +0.096 [+0.077, +0.115] (n=40) |
| c4_b0.3 | Calibrated fill-in | +0.235 [+0.212, +0.259] (n=40) |
| c4_b0.3 | ASTRID-2 fixed | +0.297 [+0.266, +0.331] (n=40) |
| c4_b0.3 | Asteroid | +0.309 [+0.285, +0.335] (n=40) |
| c4_b0.6 | ASTRAL-III | +0.087 [+0.068, +0.108] (n=40) |
| c4_b0.6 | Two-stage | +0.073 [+0.056, +0.091] (n=40) |
| c4_b0.6 | Calibrated fill-in | +0.154 [+0.130, +0.179] (n=40) |
| c4_b0.6 | ASTRID-2 fixed | +0.191 [+0.162, +0.224] (n=40) |
| c4_b0.6 | Asteroid | +0.093 [+0.070, +0.119] (n=40) |
| c8_b0 | ASTRAL-III | +0.247 [+0.221, +0.274] (n=40) |
| c8_b0 | Two-stage | +0.249 [+0.222, +0.277] (n=40) |
| c8_b0 | Calibrated fill-in | +0.351 [+0.327, +0.376] (n=40) |
| c8_b0 | ASTRID-2 fixed | +0.410 [+0.384, +0.437] (n=40) |
| c8_b0 | Asteroid | +0.580 [+0.564, +0.597] (n=40) |
| c8_b0.3 | ASTRAL-III | +0.220 [+0.196, +0.246] (n=40) |
| c8_b0.3 | Two-stage | +0.164 [+0.138, +0.191] (n=40) |
| c8_b0.3 | Calibrated fill-in | +0.306 [+0.285, +0.326] (n=40) |
| c8_b0.3 | ASTRID-2 fixed | +0.362 [+0.339, +0.386] (n=40) |
| c8_b0.3 | Asteroid | +0.427 [+0.404, +0.452] (n=40) |
| c8_b0.6 | ASTRAL-III | +0.144 [+0.122, +0.168] (n=40) |
| c8_b0.6 | Two-stage | +0.112 [+0.092, +0.132] (n=40) |
| c8_b0.6 | Calibrated fill-in | +0.221 [+0.199, +0.244] (n=40) |
| c8_b0.6 | ASTRID-2 fixed | +0.254 [+0.230, +0.280] (n=40) |
| c8_b0.6 | Asteroid | +0.186 [+0.160, +0.213] (n=40) |
| c4_b0_o0.02 | ASTRAL-III | +0.232 [+0.188, +0.281] (n=40) |
| c4_b0_o0.02 | Two-stage | +0.187 [+0.153, +0.225] (n=40) |
| c4_b0_o0.02 | Calibrated fill-in | +0.279 [+0.243, +0.318] (n=40) |
| c4_b0_o0.02 | ASTRID-2 fixed | +0.356 [+0.313, +0.401] (n=40) |
| c4_b0_o0.02 | Asteroid | +0.310 [+0.277, +0.342] (n=40) |
| c4_b0_o0.05 | ASTRAL-III | +0.244 [+0.197, +0.295] (n=40) |
| c4_b0_o0.05 | Two-stage | +0.168 [+0.128, +0.211] (n=40) |
| c4_b0_o0.05 | Calibrated fill-in | +0.244 [+0.200, +0.290] (n=40) |
| c4_b0_o0.05 | ASTRID-2 fixed | +0.274 [+0.226, +0.324] (n=40) |
| c4_b0_o0.05 | Asteroid | +0.169 [+0.135, +0.204] (n=40) |
| c4_b0_o0.1 | ASTRAL-III | +0.216 [+0.166, +0.268] (n=40) |
| c4_b0_o0.1 | Two-stage | +0.153 [+0.117, +0.193] (n=40) |
| c4_b0_o0.1 | Calibrated fill-in | +0.205 [+0.167, +0.248] (n=40) |
| c4_b0_o0.1 | ASTRID-2 fixed | +0.226 [+0.182, +0.274] (n=40) |
| c4_b0_o0.1 | Asteroid | +0.136 [+0.102, +0.170] (n=40) |
| c8_b0_o0.02 | ASTRAL-III | +0.300 [+0.265, +0.338] (n=40) |
| c8_b0_o0.02 | Two-stage | +0.259 [+0.224, +0.295] (n=40) |
| c8_b0_o0.02 | Calibrated fill-in | +0.357 [+0.325, +0.389] (n=40) |
| c8_b0_o0.02 | ASTRID-2 fixed | +0.428 [+0.393, +0.462] (n=40) |
| c8_b0_o0.02 | Asteroid | +0.516 [+0.484, +0.550] (n=40) |
| c8_b0_o0.05 | ASTRAL-III | +0.335 [+0.285, +0.387] (n=40) |
| c8_b0_o0.05 | Two-stage | +0.262 [+0.219, +0.312] (n=40) |
| c8_b0_o0.05 | Calibrated fill-in | +0.362 [+0.320, +0.408] (n=40) |
| c8_b0_o0.05 | ASTRID-2 fixed | +0.443 [+0.399, +0.491] (n=40) |
| c8_b0_o0.05 | Asteroid | +0.427 [+0.391, +0.462] (n=40) |
| c8_b0_o0.1 | ASTRAL-III | +0.350 [+0.291, +0.412] (n=40) |
| c8_b0_o0.1 | Two-stage | +0.252 [+0.203, +0.303] (n=40) |
| c8_b0_o0.1 | Calibrated fill-in | +0.360 [+0.314, +0.409] (n=40) |
| c8_b0_o0.1 | ASTRID-2 fixed | +0.439 [+0.387, +0.495] (n=40) |
| c8_b0_o0.1 | Asteroid | +0.324 [+0.276, +0.375] (n=40) |
| uniform40 | ASTRAL-III | +0.034 [+0.025, +0.043] (n=40) |
| uniform40 | Two-stage | +0.040 [+0.031, +0.050] (n=40) |
| uniform40 | Calibrated fill-in | +0.038 [+0.030, +0.047] (n=40) |
| uniform40 | ASTRID-2 fixed | +0.039 [+0.030, +0.049] (n=40) |
| uniform40 | Asteroid | +0.039 [+0.030, +0.049] (n=40) |
| nute55 | ASTRAL-III | +0.015 [+0.008, +0.024] (n=40) |
| nute55 | Two-stage | +0.017 [+0.009, +0.027] (n=40) |
| nute55 | Calibrated fill-in | +0.006 [-0.001, +0.014] (n=40) |
| nute55 | ASTRID-2 fixed | +0.005 [-0.001, +0.012] (n=40) |
| nute55 | Asteroid | +0.018 [+0.009, +0.028] (n=40) |
| nute95 | ASTRAL-III | +0.133 [+0.107, +0.163] (n=40) |
| nute95 | Two-stage | +0.099 [+0.081, +0.117] (n=40) |
| nute95 | Calibrated fill-in | +0.042 [+0.032, +0.053] (n=40) |
| nute95 | ASTRID-2 fixed | +0.042 [+0.031, +0.053] (n=40) |
| nute95 | Asteroid | +0.102 [+0.084, +0.122] (n=40) |
| morel40 | ASTRAL-III | +0.037 [+0.029, +0.045] (n=40) |
| morel40 | Two-stage | +0.039 [+0.030, +0.048] (n=40) |
| morel40 | Calibrated fill-in | +0.049 [+0.039, +0.060] (n=40) |
| morel40 | ASTRID-2 fixed | +0.049 [+0.038, +0.060] (n=40) |
| morel40 | Asteroid | +0.038 [+0.029, +0.047] (n=40) |
| u2 | ASTRAL-III | +0.060 [+0.049, +0.072] (n=40) |
| u2 | Two-stage | +0.060 [+0.048, +0.073] (n=40) |
| u2 | Calibrated fill-in | +0.073 [+0.060, +0.087] (n=40) |
| u2 | ASTRID-2 fixed | +0.074 [+0.062, +0.088] (n=40) |
| u2 | Asteroid | +0.060 [+0.048, +0.073] (n=40) |

### Between-group minus uniform mask, same number of masked entries

| Cond | Level | Method | Mean diff [95% CI] |
|---|---|---|---|
| c2_b0 | 25% | Calibrated ASTRID-2 (Python) | -0.021 [-0.031, -0.010] (n=40) |
| c2_b0 | 25% | BioNJ* | -0.005 [-0.015, +0.005] (n=40) |
| c2_b0 | 50% | Calibrated ASTRID-2 (Python) | -0.034 [-0.049, -0.020] (n=40) |
| c2_b0 | 50% | BioNJ* | -0.028 [-0.040, -0.017] (n=40) |
| c2_b0.3 | 25% | Calibrated ASTRID-2 (Python) | -0.022 [-0.032, -0.012] (n=40) |
| c2_b0.3 | 25% | BioNJ* | -0.010 [-0.018, -0.002] (n=40) |
| c2_b0.3 | 50% | Calibrated ASTRID-2 (Python) | -0.036 [-0.051, -0.023] (n=40) |
| c2_b0.3 | 50% | BioNJ* | -0.021 [-0.030, -0.011] (n=40) |
| c2_b0.6 | 25% | Calibrated ASTRID-2 (Python) | -0.036 [-0.050, -0.022] (n=40) |
| c2_b0.6 | 25% | BioNJ* | -0.022 [-0.034, -0.011] (n=40) |
| c2_b0.6 | 50% | Calibrated ASTRID-2 (Python) | -0.064 [-0.080, -0.048] (n=40) |
| c2_b0.6 | 50% | BioNJ* | -0.041 [-0.056, -0.029] (n=40) |
| c4_b0 | 25% | Calibrated ASTRID-2 (Python) | -0.025 [-0.036, -0.016] (n=40) |
| c4_b0 | 25% | BioNJ* | -0.011 [-0.021, +0.000] (n=38) |
| c4_b0 | 50% | Calibrated ASTRID-2 (Python) | -0.055 [-0.065, -0.045] (n=40) |
| c4_b0 | 50% | BioNJ* | -0.005 [-0.021, +0.011] (n=38) |
| c4_b0.3 | 25% | Calibrated ASTRID-2 (Python) | -0.048 [-0.061, -0.036] (n=40) |
| c4_b0.3 | 25% | BioNJ* | -0.032 [-0.043, -0.022] (n=37) |
| c4_b0.3 | 50% | Calibrated ASTRID-2 (Python) | -0.080 [-0.094, -0.065] (n=40) |
| c4_b0.3 | 50% | BioNJ* | -0.052 [-0.064, -0.039] (n=37) |
| c4_b0.6 | 25% | Calibrated ASTRID-2 (Python) | -0.086 [-0.098, -0.073] (n=40) |
| c4_b0.6 | 25% | BioNJ* | -0.058 [-0.074, -0.041] (n=34) |
| c4_b0.6 | 50% | Calibrated ASTRID-2 (Python) | -0.164 [-0.182, -0.147] (n=40) |
| c4_b0.6 | 50% | BioNJ* | -0.135 [-0.164, -0.108] (n=33) |
| c8_b0 | 25% | Calibrated ASTRID-2 (Python) | -0.035 [-0.045, -0.026] (n=40) |
| c8_b0 | 25% | BioNJ* | -0.031 [-0.046, -0.016] (n=18) |
| c8_b0 | 50% | Calibrated ASTRID-2 (Python) | -0.062 [-0.074, -0.051] (n=40) |
| c8_b0 | 50% | BioNJ* | -0.038 [-0.060, -0.018] (n=20) |
| c8_b0.3 | 25% | Calibrated ASTRID-2 (Python) | -0.059 [-0.071, -0.048] (n=40) |
| c8_b0.3 | 25% | BioNJ* | -0.052 [-0.073, -0.031] (n=9) |
| c8_b0.3 | 50% | Calibrated ASTRID-2 (Python) | -0.114 [-0.130, -0.099] (n=40) |
| c8_b0.3 | 50% | BioNJ* | -0.100 [-0.128, -0.067] (n=10) |
| c8_b0.6 | 25% | Calibrated ASTRID-2 (Python) | -0.102 [-0.119, -0.086] (n=40) |
| c8_b0.6 | 25% | BioNJ* | -0.007 [-0.041, +0.031] (n=3) |
| c8_b0.6 | 50% | Calibrated ASTRID-2 (Python) | -0.239 [-0.260, -0.219] (n=40) |
| c8_b0.6 | 50% | BioNJ* | -0.106 [-0.144, -0.031] (n=3) |
| c4_b0_o0.02 | 25% | Calibrated ASTRID-2 (Python) | -0.067 [-0.083, -0.051] (n=40) |
| c4_b0_o0.02 | 25% | BioNJ* | -0.030 [-0.044, -0.015] (n=39) |
| c4_b0_o0.02 | 50% | Calibrated ASTRID-2 (Python) | -0.147 [-0.174, -0.123] (n=40) |
| c4_b0_o0.02 | 50% | BioNJ* | -0.087 [-0.109, -0.066] (n=38) |
| c4_b0_o0.05 | 25% | Calibrated ASTRID-2 (Python) | -0.106 [-0.123, -0.088] (n=40) |
| c4_b0_o0.05 | 25% | BioNJ* | -0.061 [-0.075, -0.049] (n=40) |
| c4_b0_o0.05 | 50% | Calibrated ASTRID-2 (Python) | -0.248 [-0.271, -0.223] (n=40) |
| c4_b0_o0.05 | 50% | BioNJ* | -0.142 [-0.162, -0.124] (n=40) |
| c4_b0_o0.1 | 25% | Calibrated ASTRID-2 (Python) | -0.121 [-0.138, -0.104] (n=40) |
| c4_b0_o0.1 | 25% | BioNJ* | -0.078 [-0.091, -0.065] (n=40) |
| c4_b0_o0.1 | 50% | Calibrated ASTRID-2 (Python) | -0.261 [-0.291, -0.232] (n=40) |
| c4_b0_o0.1 | 50% | BioNJ* | -0.167 [-0.188, -0.147] (n=40) |
| c8_b0_o0.02 | 25% | Calibrated ASTRID-2 (Python) | -0.056 [-0.071, -0.040] (n=40) |
| c8_b0_o0.02 | 25% | BioNJ* | -0.050 [-0.064, -0.036] (n=34) |
| c8_b0_o0.02 | 50% | Calibrated ASTRID-2 (Python) | -0.131 [-0.151, -0.110] (n=40) |
| c8_b0_o0.02 | 50% | BioNJ* | -0.069 [-0.092, -0.048] (n=32) |
| c8_b0_o0.05 | 25% | Calibrated ASTRID-2 (Python) | -0.091 [-0.110, -0.072] (n=40) |
| c8_b0_o0.05 | 25% | BioNJ* | -0.051 [-0.063, -0.038] (n=35) |
| c8_b0_o0.05 | 50% | Calibrated ASTRID-2 (Python) | -0.193 [-0.219, -0.164] (n=40) |
| c8_b0_o0.05 | 50% | BioNJ* | -0.125 [-0.152, -0.097] (n=30) |
| c8_b0_o0.1 | 25% | Calibrated ASTRID-2 (Python) | -0.108 [-0.125, -0.089] (n=40) |
| c8_b0_o0.1 | 25% | BioNJ* | -0.067 [-0.080, -0.054] (n=40) |
| c8_b0_o0.1 | 50% | Calibrated ASTRID-2 (Python) | -0.240 [-0.267, -0.211] (n=40) |
| c8_b0_o0.1 | 50% | BioNJ* | -0.145 [-0.164, -0.126] (n=39) |

## H1b on SimPhy


### Change in the ASTRID gap, condition minus unpruned (ASTRID = fixed ASTRID-2)

| Gap | Cond | Matrix | Mean diff [95% CI] |
|---|---|---|---|
| ASTRID − ASTRAL-III | c2_b0 | incomplete | +0.163 [+0.140, +0.185] (n=40) |
| ASTRID − ASTRAL-III | c2_b0.3 | incomplete | +0.137 [+0.109, +0.167] (n=40) |
| ASTRID − ASTRAL-III | c2_b0.6 | incomplete | +0.070 [+0.054, +0.086] (n=40) |
| ASTRID − ASTRAL-III | c4_b0 | incomplete | +0.213 [+0.180, +0.252] (n=40) |
| ASTRID − ASTRAL-III | c4_b0.3 | incomplete | +0.182 [+0.159, +0.206] (n=40) |
| ASTRID − ASTRAL-III | c4_b0.6 | incomplete | +0.104 [+0.080, +0.128] (n=40) |
| ASTRID − ASTRAL-III | c8_b0 | incomplete | +0.163 [+0.142, +0.185] (n=40) |
| ASTRID − ASTRAL-III | c8_b0.3 | incomplete | +0.142 [+0.122, +0.160] (n=40) |
| ASTRID − ASTRAL-III | c8_b0.6 | incomplete | +0.110 [+0.093, +0.126] (n=40) |
| ASTRID − ASTRAL-III | c4_b0_o0.02 | incomplete | +0.124 [+0.091, +0.156] (n=40) |
| ASTRID − ASTRAL-III | c4_b0_o0.05 | incomplete | +0.030 [+0.001, +0.057] (n=40) |
| ASTRID − ASTRAL-III | c4_b0_o0.1 | incomplete | +0.010 [-0.018, +0.041] (n=40) |
| ASTRID − ASTRAL-III | c8_b0_o0.02 | incomplete | +0.127 [+0.107, +0.146] (n=40) |
| ASTRID − ASTRAL-III | c8_b0_o0.05 | incomplete | +0.107 [+0.083, +0.131] (n=40) |
| ASTRID − ASTRAL-III | c8_b0_o0.1 | incomplete | +0.089 [+0.067, +0.113] (n=40) |
| ASTRID − ASTRAL-III | uniform40 | complete | +0.005 [-0.005, +0.015] (n=40) |
| ASTRID − ASTRAL-III | nute55 | complete | -0.010 [-0.018, -0.002] (n=40) |
| ASTRID − ASTRAL-III | nute95 | complete | -0.092 [-0.116, -0.069] (n=40) |
| ASTRID − ASTRAL-III | morel40 | complete | +0.013 [+0.002, +0.023] (n=40) |
| ASTRID − ASTRAL-III | u2 | complete | +0.014 [+0.005, +0.024] (n=40) |
| ASTRID − Asteroid | c2_b0 | incomplete | +0.059 [+0.028, +0.090] (n=40) |
| ASTRID − Asteroid | c2_b0.3 | incomplete | +0.123 [+0.094, +0.158] (n=40) |
| ASTRID − Asteroid | c2_b0.6 | incomplete | +0.073 [+0.061, +0.086] (n=40) |
| ASTRID − Asteroid | c4_b0 | incomplete | -0.067 [-0.104, -0.027] (n=40) |
| ASTRID − Asteroid | c4_b0.3 | incomplete | -0.011 [-0.047, +0.025] (n=40) |
| ASTRID − Asteroid | c4_b0.6 | incomplete | +0.098 [+0.075, +0.122] (n=40) |
| ASTRID − Asteroid | c8_b0 | incomplete | -0.170 [-0.194, -0.148] (n=40) |
| ASTRID − Asteroid | c8_b0.3 | incomplete | -0.065 [-0.094, -0.037] (n=40) |
| ASTRID − Asteroid | c8_b0.6 | incomplete | +0.068 [+0.045, +0.088] (n=40) |
| ASTRID − Asteroid | c4_b0_o0.02 | incomplete | +0.046 [+0.007, +0.085] (n=40) |
| ASTRID − Asteroid | c4_b0_o0.05 | incomplete | +0.106 [+0.083, +0.129] (n=40) |
| ASTRID − Asteroid | c4_b0_o0.1 | incomplete | +0.091 [+0.063, +0.119] (n=40) |
| ASTRID − Asteroid | c8_b0_o0.02 | incomplete | -0.088 [-0.129, -0.050] (n=40) |
| ASTRID − Asteroid | c8_b0_o0.05 | incomplete | +0.016 [-0.016, +0.049] (n=40) |
| ASTRID − Asteroid | c8_b0_o0.1 | incomplete | +0.115 [+0.088, +0.141] (n=40) |
| ASTRID − Asteroid | uniform40 | complete | -0.000 [-0.008, +0.007] (n=40) |
| ASTRID − Asteroid | nute55 | complete | -0.012 [-0.018, -0.007] (n=40) |
| ASTRID − Asteroid | nute95 | complete | -0.061 [-0.075, -0.048] (n=40) |
| ASTRID − Asteroid | morel40 | complete | +0.012 [+0.004, +0.020] (n=40) |
| ASTRID − Asteroid | u2 | complete | +0.015 [+0.007, +0.023] (n=40) |

### Pruned minus counterfactual matrix

| Cond | Method | Mean diff [95% CI] |
|---|---|---|
| c2_b0 | BioNJ* | +0.126 [+0.113, +0.139] (n=40) |
| c2_b0 | Calibrated fill-in | +0.054 [+0.041, +0.067] (n=40) |
| c2_b0.3 | BioNJ* | +0.109 [+0.098, +0.121] (n=40) |
| c2_b0.3 | Calibrated fill-in | +0.041 [+0.028, +0.055] (n=40) |
| c2_b0.6 | BioNJ* | +0.073 [+0.063, +0.085] (n=40) |
| c2_b0.6 | Calibrated fill-in | +0.028 [+0.018, +0.039] (n=40) |
| c4_b0 | BioNJ* | +0.116 [+0.100, +0.131] (n=36) |
| c4_b0 | Calibrated fill-in | +0.066 [+0.050, +0.083] (n=40) |
| c4_b0.3 | BioNJ* | +0.123 [+0.101, +0.143] (n=38) |
| c4_b0.3 | Calibrated fill-in | +0.075 [+0.059, +0.090] (n=40) |
| c4_b0.6 | BioNJ* | +0.119 [+0.091, +0.145] (n=37) |
| c4_b0.6 | Calibrated fill-in | +0.056 [+0.042, +0.071] (n=40) |
| c8_b0 | BioNJ* | +0.098 [+0.059, +0.132] (n=14) |
| c8_b0 | Calibrated fill-in | +0.088 [+0.073, +0.104] (n=40) |
| c8_b0.3 | BioNJ* | +0.153 [+0.124, +0.183] (n=4) |
| c8_b0.3 | Calibrated fill-in | +0.087 [+0.071, +0.102] (n=40) |
| c8_b0.6 | BioNJ* | +0.234 [+0.185, +0.275] (n=6) |
| c8_b0.6 | Calibrated fill-in | +0.088 [+0.074, +0.103] (n=40) |
| c4_b0_o0.02 | BioNJ* | +0.094 [+0.069, +0.119] (n=37) |
| c4_b0_o0.02 | Calibrated fill-in | +0.057 [+0.042, +0.074] (n=40) |
| c4_b0_o0.05 | BioNJ* | +0.064 [+0.044, +0.085] (n=40) |
| c4_b0_o0.05 | Calibrated fill-in | +0.017 [-0.002, +0.034] (n=40) |
| c4_b0_o0.1 | BioNJ* | +0.065 [+0.045, +0.086] (n=40) |
| c4_b0_o0.1 | Calibrated fill-in | +0.014 [-0.002, +0.028] (n=40) |
| c8_b0_o0.02 | BioNJ* | +0.056 [+0.024, +0.090] (n=26) |
| c8_b0_o0.02 | Calibrated fill-in | +0.083 [+0.065, +0.100] (n=40) |
| c8_b0_o0.05 | BioNJ* | +0.067 [+0.043, +0.093] (n=32) |
| c8_b0_o0.05 | Calibrated fill-in | +0.070 [+0.050, +0.089] (n=40) |
| c8_b0_o0.1 | BioNJ* | +0.085 [+0.058, +0.113] (n=40) |
| c8_b0_o0.1 | Calibrated fill-in | +0.068 [+0.048, +0.088] (n=40) |

## Old H3: connectivity (c, backbone b, locus sharing o)


### Paired differences by study-combination condition

| Comparison | Cond | Mean diff [95% CI] |
|---|---|---|
| Calibrated fill-in − Asteroid | c2_b0 | -0.009 [-0.032, +0.012] (n=40) |
| Calibrated fill-in − Asteroid | c2_b0.3 | +0.080 [+0.055, +0.105] (n=40) |
| Calibrated fill-in − Asteroid | c2_b0.6 | +0.046 [+0.035, +0.057] (n=40) |
| Calibrated fill-in − Asteroid | c4_b0 | -0.179 [-0.205, -0.154] (n=40) |
| Calibrated fill-in − Asteroid | c4_b0.3 | -0.073 [-0.104, -0.044] (n=40) |
| Calibrated fill-in − Asteroid | c4_b0.6 | +0.061 [+0.039, +0.083] (n=40) |
| Calibrated fill-in − Asteroid | c8_b0 | -0.229 [-0.250, -0.208] (n=40) |
| Calibrated fill-in − Asteroid | c8_b0.3 | -0.121 [-0.146, -0.095] (n=40) |
| Calibrated fill-in − Asteroid | c8_b0.6 | +0.036 [+0.010, +0.061] (n=40) |
| Calibrated fill-in − Asteroid | c4_b0_o0.02 | -0.030 [-0.066, +0.006] (n=40) |
| Calibrated fill-in − Asteroid | c4_b0_o0.05 | +0.076 [+0.053, +0.097] (n=40) |
| Calibrated fill-in − Asteroid | c4_b0_o0.1 | +0.070 [+0.048, +0.095] (n=40) |
| Calibrated fill-in − Asteroid | c8_b0_o0.02 | -0.158 [-0.197, -0.121] (n=40) |
| Calibrated fill-in − Asteroid | c8_b0_o0.05 | -0.063 [-0.094, -0.030] (n=40) |
| Calibrated fill-in − Asteroid | c8_b0_o0.1 | +0.037 [+0.006, +0.067] (n=40) |
| Two-stage − Asteroid | c2_b0 | -0.088 [-0.109, -0.069] (n=40) |
| Two-stage − Asteroid | c2_b0.3 | -0.016 [-0.031, -0.001] (n=40) |
| Two-stage − Asteroid | c2_b0.6 | +0.000 [+0.000, +0.000] (n=40) |
| Two-stage − Asteroid | c4_b0 | -0.277 [-0.302, -0.254] (n=40) |
| Two-stage − Asteroid | c4_b0.3 | -0.213 [-0.238, -0.190] (n=40) |
| Two-stage − Asteroid | c4_b0.6 | -0.021 [-0.039, -0.005] (n=40) |
| Two-stage − Asteroid | c8_b0 | -0.332 [-0.356, -0.310] (n=40) |
| Two-stage − Asteroid | c8_b0.3 | -0.264 [-0.290, -0.237] (n=40) |
| Two-stage − Asteroid | c8_b0.6 | -0.075 [-0.097, -0.055] (n=40) |
| Two-stage − Asteroid | c4_b0_o0.02 | -0.124 [-0.156, -0.092] (n=40) |
| Two-stage − Asteroid | c4_b0_o0.05 | -0.001 [-0.020, +0.018] (n=40) |
| Two-stage − Asteroid | c4_b0_o0.1 | +0.017 [+0.003, +0.034] (n=40) |
| Two-stage − Asteroid | c8_b0_o0.02 | -0.258 [-0.299, -0.217] (n=40) |
| Two-stage − Asteroid | c8_b0_o0.05 | -0.165 [-0.203, -0.127] (n=40) |
| Two-stage − Asteroid | c8_b0_o0.1 | -0.072 [-0.102, -0.043] (n=40) |
| Calibrated fill-in − ASTRAL-III | c2_b0 | +0.101 [+0.083, +0.121] (n=40) |
| Calibrated fill-in − ASTRAL-III | c2_b0.3 | +0.100 [+0.079, +0.122] (n=40) |
| Calibrated fill-in − ASTRAL-III | c2_b0.6 | +0.050 [+0.034, +0.066] (n=40) |
| Calibrated fill-in − ASTRAL-III | c4_b0 | +0.107 [+0.084, +0.128] (n=40) |
| Calibrated fill-in − ASTRAL-III | c4_b0.3 | +0.126 [+0.109, +0.142] (n=40) |
| Calibrated fill-in − ASTRAL-III | c4_b0.6 | +0.073 [+0.054, +0.093] (n=40) |
| Calibrated fill-in − ASTRAL-III | c8_b0 | +0.111 [+0.092, +0.130] (n=40) |
| Calibrated fill-in − ASTRAL-III | c8_b0.3 | +0.093 [+0.074, +0.111] (n=40) |
| Calibrated fill-in − ASTRAL-III | c8_b0.6 | +0.084 [+0.065, +0.102] (n=40) |
| Calibrated fill-in − ASTRAL-III | c4_b0_o0.02 | +0.053 [+0.030, +0.078] (n=40) |
| Calibrated fill-in − ASTRAL-III | c4_b0_o0.05 | +0.006 [-0.016, +0.030] (n=40) |
| Calibrated fill-in − ASTRAL-III | c4_b0_o0.1 | -0.004 [-0.027, +0.022] (n=40) |
| Calibrated fill-in − ASTRAL-III | c8_b0_o0.02 | +0.063 [+0.046, +0.081] (n=40) |
| Calibrated fill-in − ASTRAL-III | c8_b0_o0.05 | +0.034 [+0.006, +0.063] (n=40) |
| Calibrated fill-in − ASTRAL-III | c8_b0_o0.1 | +0.017 [-0.007, +0.045] (n=40) |
| Two-stage − ASTRAL-III | c2_b0 | +0.022 [+0.008, +0.036] (n=40) |
| Two-stage − ASTRAL-III | c2_b0.3 | +0.004 [-0.006, +0.016] (n=40) |
| Two-stage − ASTRAL-III | c2_b0.6 | +0.004 [-0.007, +0.014] (n=40) |
| Two-stage − ASTRAL-III | c4_b0 | +0.009 [-0.014, +0.031] (n=40) |
| Two-stage − ASTRAL-III | c4_b0.3 | -0.014 [-0.028, -0.001] (n=40) |
| Two-stage − ASTRAL-III | c4_b0.6 | -0.009 [-0.026, +0.007] (n=40) |
| Two-stage − ASTRAL-III | c8_b0 | +0.008 [-0.011, +0.027] (n=40) |
| Two-stage − ASTRAL-III | c8_b0.3 | -0.051 [-0.066, -0.035] (n=40) |
| Two-stage − ASTRAL-III | c8_b0.6 | -0.027 [-0.040, -0.015] (n=40) |
| Two-stage − ASTRAL-III | c4_b0_o0.02 | -0.040 [-0.059, -0.021] (n=40) |
| Two-stage − ASTRAL-III | c4_b0_o0.05 | -0.070 [-0.093, -0.046] (n=40) |
| Two-stage − ASTRAL-III | c4_b0_o0.1 | -0.057 [-0.078, -0.033] (n=40) |
| Two-stage − ASTRAL-III | c8_b0_o0.02 | -0.036 [-0.052, -0.020] (n=40) |
| Two-stage − ASTRAL-III | c8_b0_o0.05 | -0.068 [-0.092, -0.044] (n=40) |
| Two-stage − ASTRAL-III | c8_b0_o0.1 | -0.092 [-0.114, -0.069] (n=40) |

## H2 and H3 on SimPhy


### Paired differences on SimPhy study-combination data

| Comparison | Subset | Mean diff [95% CI] |
|---|---|---|
| Calibrated fill-in − ASTRID-2 fixed | all | -0.056 [-0.061, -0.052] (n=600) |
| Calibrated fill-in − ASTRID-2 fixed | high | -0.078 [-0.085, -0.071] (n=300) |
| Calibrated fill-in − ASTRID-2 fixed | mod | -0.035 [-0.039, -0.031] (n=300) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | all | -0.041 [-0.046, -0.036] (n=600) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | high | -0.066 [-0.074, -0.059] (n=300) |
| ASTRID-2 fixed + calibrated − ASTRID-2 fixed | mod | -0.016 [-0.021, -0.012] (n=300) |
| Calibrated fill-in − NJ* | all | -0.059 [-0.066, -0.052] (n=515) |
| Calibrated fill-in − NJ* | high | -0.053 [-0.061, -0.044] (n=267) |
| Calibrated fill-in − NJ* | mod | -0.065 [-0.076, -0.055] (n=248) |
| Calibrated fill-in − BioNJ* | all | -0.064 [-0.071, -0.057] (n=508) |
| Calibrated fill-in − BioNJ* | high | -0.056 [-0.065, -0.048] (n=264) |
| Calibrated fill-in − BioNJ* | mod | -0.073 [-0.083, -0.062] (n=244) |
| Calibrated fill-in − MVR* | all | -0.066 [-0.074, -0.060] (n=512) |
| Calibrated fill-in − MVR* | high | -0.062 [-0.072, -0.053] (n=274) |
| Calibrated fill-in − MVR* | mod | -0.071 [-0.081, -0.061] (n=238) |
| Two-stage − Calibrated fill-in | all | -0.096 [-0.100, -0.091] (n=600) |
| Two-stage − Calibrated fill-in | high | -0.094 [-0.101, -0.088] (n=300) |
| Two-stage − Calibrated fill-in | mod | -0.097 [-0.103, -0.091] (n=300) |
| Two-stage − Asteroid | all | -0.126 [-0.137, -0.115] (n=600) |
| Two-stage − Asteroid | high | -0.099 [-0.113, -0.086] (n=300) |
| Two-stage − Asteroid | mod | -0.153 [-0.170, -0.135] (n=300) |
| Two-stage − NJ* | all | -0.150 [-0.158, -0.142] (n=515) |
| Two-stage − NJ* | high | -0.144 [-0.154, -0.135] (n=267) |
| Two-stage − NJ* | mod | -0.156 [-0.168, -0.144] (n=248) |
| Two-stage − BioNJ* | all | -0.155 [-0.163, -0.148] (n=508) |
| Two-stage − BioNJ* | high | -0.147 [-0.157, -0.138] (n=264) |
| Two-stage − BioNJ* | mod | -0.163 [-0.175, -0.152] (n=244) |
| Two-stage − MVR* | all | -0.157 [-0.164, -0.150] (n=512) |
| Two-stage − MVR* | high | -0.155 [-0.166, -0.144] (n=274) |
| Two-stage − MVR* | mod | -0.159 [-0.170, -0.149] (n=238) |
| Two-stage − ASTRAL-III | all | -0.028 [-0.033, -0.022] (n=600) |
| Two-stage − ASTRAL-III | high | -0.034 [-0.043, -0.025] (n=300) |
| Two-stage − ASTRAL-III | mod | -0.021 [-0.027, -0.015] (n=300) |

## Extra methods


### Extra methods on study-combination data: mean error, failures, and paired difference to a reference

| Dataset | Method | Mean | Failures | Minus | Mean diff [95% CI] |
|---|---|---|---|---|---|
| njm | TREE-QMC | 0.331 | 0/120 | Calibrated fill-in | +0.020 [+0.000, +0.038] (n=120) |
| njm | TREE-QMC | 0.331 | 0/120 | Two-stage | +0.105 [+0.086, +0.125] (n=120) |
| njm | TREE-QMC | 0.331 | 0/120 | ASTRAL-III | +0.114 [+0.094, +0.133] (n=120) |
| njm | Quartet method (full) | 0.390 | 0/120 | Calibrated fill-in | +0.079 [+0.065, +0.093] (n=120) |
| njm | Quartet method (full) | 0.390 | 0/120 | Two-stage | +0.165 [+0.150, +0.181] (n=120) |
| njm | Quartet method (full) | 0.390 | 0/120 | ASTRAL-III | +0.174 [+0.160, +0.187] (n=120) |
| njm | Quartet method (partial) | 0.393 | 0/120 | Calibrated fill-in | +0.082 [+0.067, +0.096] (n=120) |
| njm | Quartet method (partial) | 0.393 | 0/120 | Two-stage | +0.168 [+0.152, +0.184] (n=120) |
| njm | Quartet method (partial) | 0.393 | 0/120 | ASTRAL-III | +0.177 [+0.162, +0.191] (n=120) |
| njm | SDM + MVR* | 0.238 | 113/120 | Calibrated fill-in | -0.017 [-0.087, +0.079] (n=7) |
| njm | SDM + MVR* | 0.238 | 113/120 | Two-stage | +0.068 [+0.010, +0.152] (n=7) |
| njm | SDM + MVR* | 0.238 | 113/120 | ASTRAL-III | +0.047 [-0.009, +0.125] (n=7) |
| njm | SDM + BioNJ* | 0.229 | 113/120 | Calibrated fill-in | -0.026 [-0.089, +0.057] (n=7) |
| njm | SDM + BioNJ* | 0.229 | 113/120 | Two-stage | +0.060 [+0.009, +0.128] (n=7) |
| njm | SDM + BioNJ* | 0.229 | 113/120 | ASTRAL-III | +0.038 [-0.009, +0.102] (n=7) |
| njm | Four-point + FastME | - | 120/120 | Calibrated fill-in | - |
| njm | Four-point + FastME | - | 120/120 | Two-stage | - |
| njm | Four-point + FastME | - | 120/120 | ASTRAL-III | - |
| njm | MVR* (D²/N) | 0.348 | 16/120 | Calibrated fill-in | +0.035 [+0.022, +0.047] (n=104) |
| njm | MVR* (D²/N) | 0.348 | 16/120 | Two-stage | +0.119 [+0.106, +0.134] (n=104) |
| njm | MVR* (D²/N) | 0.348 | 16/120 | ASTRAL-III | +0.135 [+0.123, +0.146] (n=104) |
| njm | MVR* (empirical var) | 0.354 | 10/120 | Calibrated fill-in | +0.044 [+0.032, +0.057] (n=110) |
| njm | MVR* (empirical var) | 0.354 | 10/120 | Two-stage | +0.130 [+0.115, +0.144] (n=110) |
| njm | MVR* (empirical var) | 0.354 | 10/120 | ASTRAL-III | +0.142 [+0.131, +0.153] (n=110) |
| nute | TREE-QMC | 0.332 | 0/80 | Calibrated fill-in | -0.071 [-0.104, -0.038] (n=80) |
| nute | TREE-QMC | 0.332 | 0/80 | Two-stage | +0.094 [+0.065, +0.124] (n=80) |
| nute | TREE-QMC | 0.332 | 0/80 | ASTRAL-III | +0.102 [+0.074, +0.130] (n=80) |
| nute | Quartet method (full) | 0.434 | 0/80 | Calibrated fill-in | +0.031 [+0.005, +0.058] (n=80) |
| nute | Quartet method (full) | 0.434 | 0/80 | Two-stage | +0.196 [+0.169, +0.224] (n=80) |
| nute | Quartet method (full) | 0.434 | 0/80 | ASTRAL-III | +0.205 [+0.178, +0.229] (n=80) |
| nute | Quartet method (partial) | 0.418 | 0/80 | Calibrated fill-in | +0.015 [-0.007, +0.037] (n=80) |
| nute | Quartet method (partial) | 0.418 | 0/80 | Two-stage | +0.179 [+0.155, +0.204] (n=80) |
| nute | Quartet method (partial) | 0.418 | 0/80 | ASTRAL-III | +0.188 [+0.165, +0.212] (n=80) |
| nute | SDM + MVR* | 0.265 | 30/80 | Calibrated fill-in | -0.123 [-0.153, -0.090] (n=50) |
| nute | SDM + MVR* | 0.265 | 30/80 | Two-stage | +0.023 [-0.009, +0.054] (n=50) |
| nute | SDM + MVR* | 0.265 | 30/80 | ASTRAL-III | +0.044 [+0.017, +0.070] (n=50) |
| nute | SDM + BioNJ* | 0.267 | 30/80 | Calibrated fill-in | -0.121 [-0.150, -0.091] (n=50) |
| nute | SDM + BioNJ* | 0.267 | 30/80 | Two-stage | +0.024 [-0.006, +0.057] (n=50) |
| nute | SDM + BioNJ* | 0.267 | 30/80 | ASTRAL-III | +0.045 [+0.018, +0.074] (n=50) |
| nute | Four-point + FastME | 0.808 | 66/80 | Calibrated fill-in | +0.255 [+0.174, +0.339] (n=14) |
| nute | Four-point + FastME | 0.808 | 66/80 | Two-stage | +0.429 [+0.336, +0.516] (n=14) |
| nute | Four-point + FastME | 0.808 | 66/80 | ASTRAL-III | +0.426 [+0.339, +0.510] (n=14) |
| nute | MVR* (D²/N) | 0.505 | 0/80 | Calibrated fill-in | +0.102 [+0.079, +0.127] (n=80) |
| nute | MVR* (D²/N) | 0.505 | 0/80 | Two-stage | +0.267 [+0.242, +0.294] (n=80) |
| nute | MVR* (D²/N) | 0.505 | 0/80 | ASTRAL-III | +0.276 [+0.248, +0.303] (n=80) |
| nute | MVR* (empirical var) | 0.510 | 0/80 | Calibrated fill-in | +0.107 [+0.084, +0.131] (n=80) |
| nute | MVR* (empirical var) | 0.510 | 0/80 | Two-stage | +0.271 [+0.246, +0.299] (n=80) |
| nute | MVR* (empirical var) | 0.510 | 0/80 | ASTRAL-III | +0.280 [+0.252, +0.309] (n=80) |
| onekp | TREE-QMC | 0.240 | 0/30 | Calibrated fill-in | -0.069 [-0.104, -0.034] (n=30) |
| onekp | TREE-QMC | 0.240 | 0/30 | Two-stage | +0.038 [+0.010, +0.067] (n=30) |
| onekp | TREE-QMC | 0.240 | 0/30 | ASTRAL-III | +0.045 [+0.021, +0.073] (n=30) |
| onekp | Quartet method (full) | 0.311 | 0/30 | Calibrated fill-in | +0.002 [-0.028, +0.030] (n=30) |
| onekp | Quartet method (full) | 0.311 | 0/30 | Two-stage | +0.110 [+0.085, +0.133] (n=30) |
| onekp | Quartet method (full) | 0.311 | 0/30 | ASTRAL-III | +0.116 [+0.092, +0.140] (n=30) |
| onekp | Quartet method (partial) | 0.316 | 0/30 | Calibrated fill-in | +0.007 [-0.016, +0.029] (n=30) |
| onekp | Quartet method (partial) | 0.316 | 0/30 | Two-stage | +0.115 [+0.096, +0.135] (n=30) |
| onekp | Quartet method (partial) | 0.316 | 0/30 | ASTRAL-III | +0.122 [+0.099, +0.145] (n=30) |
| onekp | SDM + MVR* | - | 30/30 | Calibrated fill-in | - |
| onekp | SDM + MVR* | - | 30/30 | Two-stage | - |
| onekp | SDM + MVR* | - | 30/30 | ASTRAL-III | - |
| onekp | SDM + BioNJ* | - | 30/30 | Calibrated fill-in | - |
| onekp | SDM + BioNJ* | - | 30/30 | Two-stage | - |
| onekp | SDM + BioNJ* | - | 30/30 | ASTRAL-III | - |
| onekp | Four-point + FastME | - | 30/30 | Calibrated fill-in | - |
| onekp | Four-point + FastME | - | 30/30 | Two-stage | - |
| onekp | Four-point + FastME | - | 30/30 | ASTRAL-III | - |
| onekp | MVR* (D²/N) | 0.291 | 7/30 | Calibrated fill-in | +0.017 [-0.018, +0.053] (n=23) |
| onekp | MVR* (D²/N) | 0.291 | 7/30 | Two-stage | +0.124 [+0.102, +0.148] (n=23) |
| onekp | MVR* (D²/N) | 0.291 | 7/30 | ASTRAL-III | +0.130 [+0.107, +0.153] (n=23) |
| onekp | MVR* (empirical var) | 0.320 | 5/30 | Calibrated fill-in | +0.025 [-0.005, +0.055] (n=25) |
| onekp | MVR* (empirical var) | 0.320 | 5/30 | Two-stage | +0.135 [+0.114, +0.158] (n=25) |
| onekp | MVR* (empirical var) | 0.320 | 5/30 | ASTRAL-III | +0.137 [+0.114, +0.159] (n=25) |
| simphy | TREE-QMC | 0.281 | 0/600 | Calibrated fill-in | -0.024 [-0.032, -0.017] (n=600) |
| simphy | TREE-QMC | 0.281 | 0/600 | Two-stage | +0.071 [+0.063, +0.079] (n=600) |
| simphy | TREE-QMC | 0.281 | 0/600 | ASTRAL-III | +0.043 [+0.035, +0.052] (n=600) |
| simphy | Quartet method (full) | 0.384 | 0/600 | Calibrated fill-in | +0.079 [+0.071, +0.087] (n=600) |
| simphy | Quartet method (full) | 0.384 | 0/600 | Two-stage | +0.174 [+0.165, +0.184] (n=600) |
| simphy | Quartet method (full) | 0.384 | 0/600 | ASTRAL-III | +0.147 [+0.136, +0.157] (n=600) |
| simphy | Quartet method (partial) | 0.362 | 0/600 | Calibrated fill-in | +0.057 [+0.050, +0.064] (n=600) |
| simphy | Quartet method (partial) | 0.362 | 0/600 | Two-stage | +0.153 [+0.144, +0.161] (n=600) |
| simphy | Quartet method (partial) | 0.362 | 0/600 | ASTRAL-III | +0.125 [+0.116, +0.134] (n=600) |
| simphy | SDM + MVR* | 0.297 | 400/600 | Calibrated fill-in | +0.052 [+0.032, +0.071] (n=200) |
| simphy | SDM + MVR* | 0.297 | 400/600 | Two-stage | +0.141 [+0.121, +0.161] (n=200) |
| simphy | SDM + MVR* | 0.297 | 400/600 | ASTRAL-III | +0.125 [+0.108, +0.143] (n=200) |
| simphy | SDM + BioNJ* | 0.297 | 405/600 | Calibrated fill-in | +0.052 [+0.033, +0.072] (n=195) |
| simphy | SDM + BioNJ* | 0.297 | 405/600 | Two-stage | +0.140 [+0.121, +0.160] (n=195) |
| simphy | SDM + BioNJ* | 0.297 | 405/600 | ASTRAL-III | +0.125 [+0.107, +0.142] (n=195) |
| simphy | Four-point + FastME | 0.258 | 597/600 | Calibrated fill-in | +0.017 [+0.000, +0.051] (n=3) |
| simphy | Four-point + FastME | 0.258 | 597/600 | Two-stage | +0.076 [+0.021, +0.124] (n=3) |
| simphy | Four-point + FastME | 0.258 | 597/600 | ASTRAL-III | +0.124 [+0.031, +0.278] (n=3) |
| simphy | MVR* (D²/N) | 0.380 | 96/600 | Calibrated fill-in | +0.077 [+0.070, +0.085] (n=504) |
| simphy | MVR* (D²/N) | 0.380 | 96/600 | Two-stage | +0.168 [+0.160, +0.175] (n=504) |
| simphy | MVR* (D²/N) | 0.380 | 96/600 | ASTRAL-III | +0.139 [+0.132, +0.148] (n=504) |
| simphy | MVR* (empirical var) | 0.376 | 86/600 | Calibrated fill-in | +0.072 [+0.066, +0.079] (n=514) |
| simphy | MVR* (empirical var) | 0.376 | 86/600 | Two-stage | +0.163 [+0.156, +0.171] (n=514) |
| simphy | MVR* (empirical var) | 0.376 | 86/600 | ASTRAL-III | +0.136 [+0.128, +0.144] (n=514) |

## Concatenation on SimPhy


### Concatenation minus summary methods, same replicate and condition

| Method | Cond | Minus | Mean diff [95% CI] |
|---|---|---|---|
| Concatenation (FastTree) | full | ASTRAL-III (estimated gene trees) | +0.037 [+0.020, +0.054] (n=20) |
| Concatenation (FastTree) | full | Two-stage (estimated gene trees) | +0.033 [+0.017, +0.048] (n=20) |
| Concatenation (FastTree) | c2_b0 | ASTRAL-III (estimated gene trees) | +0.053 [+0.023, +0.085] (n=20) |
| Concatenation (FastTree) | c2_b0 | Two-stage (estimated gene trees) | +0.036 [+0.001, +0.069] (n=20) |
| Concatenation (FastTree) | c2_b0.3 | ASTRAL-III (estimated gene trees) | +0.038 [+0.016, +0.063] (n=20) |
| Concatenation (FastTree) | c2_b0.3 | Two-stage (estimated gene trees) | +0.030 [+0.009, +0.055] (n=20) |
| Concatenation (FastTree) | c2_b0.6 | ASTRAL-III (estimated gene trees) | +0.050 [+0.024, +0.078] (n=20) |
| Concatenation (FastTree) | c2_b0.6 | Two-stage (estimated gene trees) | +0.051 [+0.027, +0.079] (n=20) |
| Concatenation (FastTree) | c4_b0 | ASTRAL-III (estimated gene trees) | +0.024 [-0.021, +0.071] (n=20) |
| Concatenation (FastTree) | c4_b0 | Two-stage (estimated gene trees) | +0.017 [-0.023, +0.062] (n=20) |
| Concatenation (FastTree) | c4_b0.3 | ASTRAL-III (estimated gene trees) | +0.042 [+0.012, +0.076] (n=20) |
| Concatenation (FastTree) | c4_b0.3 | Two-stage (estimated gene trees) | +0.056 [+0.032, +0.085] (n=20) |
| Concatenation (FastTree) | c4_b0.6 | ASTRAL-III (estimated gene trees) | +0.038 [+0.010, +0.068] (n=20) |
| Concatenation (FastTree) | c4_b0.6 | Two-stage (estimated gene trees) | +0.053 [+0.023, +0.083] (n=20) |
| Concatenation (FastTree) | c8_b0 | ASTRAL-III (estimated gene trees) | -0.006 [-0.044, +0.036] (n=20) |
| Concatenation (FastTree) | c8_b0 | Two-stage (estimated gene trees) | -0.026 [-0.063, +0.015] (n=20) |
| Concatenation (FastTree) | c8_b0.3 | ASTRAL-III (estimated gene trees) | -0.014 [-0.049, +0.023] (n=20) |
| Concatenation (FastTree) | c8_b0.3 | Two-stage (estimated gene trees) | +0.045 [+0.005, +0.086] (n=20) |
| Concatenation (FastTree) | c8_b0.6 | ASTRAL-III (estimated gene trees) | +0.021 [-0.006, +0.051] (n=20) |
| Concatenation (FastTree) | c8_b0.6 | Two-stage (estimated gene trees) | +0.058 [+0.027, +0.089] (n=20) |
| Concatenation (FastTree) | c4_b0_o0.02 | ASTRAL-III (estimated gene trees) | +0.003 [-0.037, +0.040] (n=20) |
| Concatenation (FastTree) | c4_b0_o0.02 | Two-stage (estimated gene trees) | +0.036 [+0.001, +0.070] (n=20) |
| Concatenation (FastTree) | c4_b0_o0.05 | ASTRAL-III (estimated gene trees) | +0.020 [-0.027, +0.068] (n=20) |
| Concatenation (FastTree) | c4_b0_o0.05 | Two-stage (estimated gene trees) | +0.109 [+0.066, +0.152] (n=20) |
| Concatenation (FastTree) | c4_b0_o0.1 | ASTRAL-III (estimated gene trees) | +0.007 [-0.028, +0.044] (n=20) |
| Concatenation (FastTree) | c4_b0_o0.1 | Two-stage (estimated gene trees) | +0.074 [+0.034, +0.115] (n=20) |
| Concatenation (FastTree) | c8_b0_o0.02 | ASTRAL-III (estimated gene trees) | +0.002 [-0.033, +0.037] (n=20) |
| Concatenation (FastTree) | c8_b0_o0.02 | Two-stage (estimated gene trees) | +0.030 [-0.001, +0.062] (n=20) |
| Concatenation (FastTree) | c8_b0_o0.05 | ASTRAL-III (estimated gene trees) | +0.017 [-0.028, +0.066] (n=20) |
| Concatenation (FastTree) | c8_b0_o0.05 | Two-stage (estimated gene trees) | +0.080 [+0.039, +0.120] (n=20) |
| Concatenation (FastTree) | c8_b0_o0.1 | ASTRAL-III (estimated gene trees) | +0.004 [-0.038, +0.051] (n=20) |
| Concatenation (FastTree) | c8_b0_o0.1 | Two-stage (estimated gene trees) | +0.101 [+0.061, +0.141] (n=20) |
| Concatenation (FastTree) | uniform40 | ASTRAL-III (estimated gene trees) | +0.050 [+0.030, +0.070] (n=20) |
| Concatenation (FastTree) | uniform40 | Two-stage (estimated gene trees) | +0.039 [+0.020, +0.059] (n=20) |
| Concatenation (FastTree) | nute55 | ASTRAL-III (estimated gene trees) | +0.056 [+0.034, +0.080] (n=20) |
| Concatenation (FastTree) | nute55 | Two-stage (estimated gene trees) | +0.053 [+0.030, +0.077] (n=20) |
| Concatenation (FastTree) | nute95 | ASTRAL-III (estimated gene trees) | +0.030 [+0.004, +0.058] (n=20) |
| Concatenation (FastTree) | nute95 | Two-stage (estimated gene trees) | +0.069 [+0.044, +0.096] (n=20) |
| Concatenation (FastTree) | morel40 | ASTRAL-III (estimated gene trees) | +0.065 [+0.035, +0.095] (n=20) |
| Concatenation (FastTree) | morel40 | Two-stage (estimated gene trees) | +0.058 [+0.029, +0.087] (n=20) |
| Concatenation (FastTree) | u2 | ASTRAL-III (estimated gene trees) | +0.047 [+0.019, +0.077] (n=20) |
| Concatenation (FastTree) | u2 | Two-stage (estimated gene trees) | +0.049 [+0.022, +0.077] (n=20) |
| Concatenation (FastTree) | all study-combination | ASTRAL-III | +0.020 [+0.010, +0.030] (n=300) |
| Concatenation (FastTree) | all study-combination | Two-stage | +0.050 [+0.040, +0.060] (n=300) |
| Concatenation (FastTree) | all | ASTRAL-III | +0.028 [+0.020, +0.036] (n=420) |
| Concatenation (FastTree) | all | Two-stage | +0.050 [+0.042, +0.058] (n=420) |
| Concatenation (IQ-TREE 2) | all study-combination | ASTRAL-III | -0.074 [-0.108, -0.040] (n=30) |
| Concatenation (IQ-TREE 2) | all study-combination | Two-stage | -0.048 [-0.088, -0.012] (n=30) |
| Concatenation (IQ-TREE 2) | all study-combination | Concatenation (FastTree) | -0.112 [-0.163, -0.066] (n=30) |
| Concatenation (IQ-TREE 2) | all | ASTRAL-III | -0.047 [-0.076, -0.019] (n=42) |
| Concatenation (IQ-TREE 2) | all | Two-stage | -0.028 [-0.058, +0.001] (n=42) |
| Concatenation (IQ-TREE 2) | all | Concatenation (FastTree) | -0.091 [-0.129, -0.055] (n=42) |
