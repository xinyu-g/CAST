# Gate 1 follow-up: calibrated fill-in variants on Columbicola skims

Same masks, seeds and reference as skims_columbicola.md. bl = fill from least-squares branch-length path distances; _bionj = start from the BioNJ* tree instead of UPGMA*.

## Mean nRF

| cond | njs | bionjs | calpy | calpy_bionj | bl_upgma | bl_bionj |
|---|---|---|---|---|---|---|
| full | 0.086 | 0.069 | 0.086 | 0.086 | 0.086 | 0.086 |
| c2 | 0.102 | 0.093 | 0.324 | 0.281 | 0.088 | 0.081 |
| c4 | 0.162 | 0.153 (1F) | 0.409 | 0.351 (1F) | 0.088 | 0.136 (1F) |
| c8 | 0.251 (1F) | 0.281 | 0.423 | 0.407 | 0.122 | 0.134 |

## Paired differences (nRF, first − second, masked runs)

| pair | diff [95% CI] |
|---|---|
| bl_upgma − njs | -0.070 [-0.095, -0.045] (n=29) |
| calpy_bionj − njs | +0.176 [+0.158, +0.193] (n=28) |
| bl_bionj − njs | -0.052 [-0.081, -0.025] (n=28) |
| bl_bionj − bionjs | -0.060 [-0.091, -0.033] (n=29) |
| bl_upgma − calpy | -0.286 [-0.307, -0.265] (n=30) |
| calpy_bionj − calpy | -0.038 [-0.057, -0.020] (n=29) |

## Mean nQD

| cond | njs | bionjs | calpy | calpy_bionj | bl_upgma | bl_bionj |
|---|---|---|---|---|---|---|
| full | 0.092 | 0.027 | 0.096 | 0.096 | 0.096 | 0.096 |
| c2 | 0.095 | 0.088 | 0.266 | 0.168 | 0.053 | 0.074 |
| c4 | 0.195 | 0.199 (1F) | 0.372 | 0.295 (1F) | 0.070 | 0.169 (1F) |
| c8 | 0.144 (1F) | 0.150 | 0.345 | 0.241 | 0.108 | 0.118 |

## Paired differences (nQD, first − second, masked runs)

| pair | diff [95% CI] |
|---|---|
| bl_upgma − njs | -0.067 [-0.099, -0.037] (n=29) |
| calpy_bionj − njs | +0.093 [+0.073, +0.117] (n=28) |
| bl_bionj − njs | -0.020 [-0.042, +0.003] (n=28) |
| bl_bionj − bionjs | -0.025 [-0.040, -0.013] (n=29) |
| bl_upgma − calpy | -0.250 [-0.275, -0.225] (n=30) |
| calpy_bionj − calpy | -0.093 [-0.124, -0.062] (n=29) |

