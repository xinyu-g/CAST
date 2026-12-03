# Step 1: bound-constrained refill (M1) on Columbicola skims

Same masks, seeds and reference as skims_columbicola.md. Script `pilot/skims/columbicola_bounds.py`.

## Mean nRF

| cond | njs | bionjs | tri_fme | bl_upgma | bnd_bl | bnd_cal | bnd_bl_it | bnd_bl_soft | bnd_bl_bionj |
|---|---|---|---|---|---|---|---|---|---|
| full | 0.086 | 0.069 | 0.086 | 0.086 | 0.086 | 0.086 | 0.086 | 0.086 | 0.086 |
| c2 | 0.102 | 0.093 | 0.150 | 0.088 | 0.088 | 0.324 | 0.107 | 0.088 | 0.081 |
| c4 | 0.162 | 0.153 (1F) | 0.248 | 0.088 | 0.088 | 0.412 | 0.098 | 0.088 | 0.133 |
| c8 | 0.251 (1F) | 0.281 | 0.395 | 0.122 | 0.122 | 0.421 | 0.138 | 0.122 | 0.131 |

## Paired differences (nRF, first − second, masked runs)

| pair | diff [95% CI] |
|---|---|
| bnd_bl − tri_fme | -0.165 [-0.200, -0.131] (n=30) |
| bnd_bl − bl_upgma | +0.000 [+0.000, +0.000] (n=30) |
| bnd_cal − tri_fme | +0.121 [+0.090, +0.154] (n=30) |
| bnd_cal − bl_upgma | +0.286 [+0.266, +0.307] (n=30) |
| bnd_bl_it − bl_upgma | +0.015 [+0.006, +0.025] (n=30) |
| bnd_bl_soft − bl_upgma | +0.000 [+0.000, +0.000] (n=30) |
| bnd_bl_bionj − bl_upgma | +0.016 [-0.003, +0.036] (n=30) |
| bl_upgma − tri_fme | -0.165 [-0.200, -0.131] (n=30) |
| bnd_bl − njs | -0.070 [-0.095, -0.045] (n=29) |

## Mean nQD

| cond | njs | bionjs | tri_fme | bl_upgma | bnd_bl | bnd_cal | bnd_bl_it | bnd_bl_soft | bnd_bl_bionj |
|---|---|---|---|---|---|---|---|---|---|
| full | 0.092 | 0.027 | 0.096 | 0.096 | 0.096 | 0.096 | 0.096 | 0.096 | 0.096 |
| c2 | 0.095 | 0.088 | 0.132 | 0.053 | 0.053 | 0.266 | 0.073 | 0.053 | 0.074 |
| c4 | 0.195 | 0.199 (1F) | 0.135 | 0.070 | 0.070 | 0.372 | 0.078 | 0.070 | 0.163 |
| c8 | 0.144 (1F) | 0.150 | 0.220 | 0.108 | 0.108 | 0.342 | 0.096 | 0.108 | 0.115 |

## Paired differences (nQD, first − second, masked runs)

| pair | diff [95% CI] |
|---|---|
| bnd_bl − tri_fme | -0.085 [-0.108, -0.061] (n=30) |
| bnd_bl − bl_upgma | +0.000 [+0.000, +0.000] (n=30) |
| bnd_cal − tri_fme | +0.164 [+0.130, +0.199] (n=30) |
| bnd_cal − bl_upgma | +0.250 [+0.224, +0.275] (n=30) |
| bnd_bl_it − bl_upgma | +0.005 [-0.007, +0.017] (n=30) |
| bnd_bl_soft − bl_upgma | +0.000 [+0.000, +0.000] (n=30) |
| bnd_bl_bionj − bl_upgma | +0.041 [+0.017, +0.069] (n=30) |
| bl_upgma − tri_fme | -0.085 [-0.108, -0.061] (n=30) |
| bnd_bl − njs | -0.067 [-0.099, -0.037] (n=29) |

