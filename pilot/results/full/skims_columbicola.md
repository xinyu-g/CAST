# Gate 1: Columbicola genome skims (61 taxa, Skmer JC distances), study-structured masking

Complete matrix: 0 saturated pairs (Skmer 5.0, treated as missing). Reference: ASTRAL tree of Boyd et al. 2017 (977 genes). Masked runs: 10 random draws of outgroups and backbone per c.

## Mean nRF

| cond | n | missing | njs | bionjs | mvrs | calpy | xia | tri_fme | fastme |
|---|---|---|---|---|---|---|---|---|---|
| full | 1 | 0.00 | 0.086 | 0.069 | 0.069 | 0.086 | 0.086 | 0.086 | 0.086 |
| c2 | 10 | 0.44 | 0.102 | 0.093 | 0.104 | 0.324 | 0.428 | 0.150 | - |
| c4 | 10 | 0.61 | 0.162 | 0.153 (1F) | 0.163 (1F) | 0.409 | 0.583 | 0.248 | - |
| c8 | 10 | 0.75 | 0.251 (1F) | 0.281 | 0.247 (1F) | 0.423 | 0.795 | 0.395 | - |

## Paired differences (nRF, first − second, all masked runs)

| pair | diff [95% CI] |
|---|---|
| calpy − tri_fme | +0.121 [+0.090, +0.153] (n=30) |
| calpy − xia | -0.217 [-0.263, -0.170] (n=30) |
| calpy − njs | +0.215 [+0.190, +0.240] (n=29) |
| calpy − bionjs | +0.208 [+0.175, +0.237] (n=29) |
| calpy − mvrs | +0.214 [+0.185, +0.242] (n=28) |
| tri_fme − njs | +0.092 [+0.061, +0.121] (n=29) |

## Mean nQD

| cond | n | missing | njs | bionjs | mvrs | calpy | xia | tri_fme | fastme |
|---|---|---|---|---|---|---|---|---|---|
| full | 1 | 0.00 | 0.092 | 0.027 | 0.027 | 0.096 | 0.096 | 0.096 | 0.096 |
| c2 | 10 | 0.44 | 0.095 | 0.088 | 0.105 | 0.266 | 0.168 | 0.132 | - |
| c4 | 10 | 0.61 | 0.195 | 0.199 (1F) | 0.194 (1F) | 0.372 | 0.218 | 0.135 | - |
| c8 | 10 | 0.75 | 0.144 (1F) | 0.150 | 0.123 (1F) | 0.345 | 0.238 | 0.220 | - |

## Paired differences (nQD, first − second, all masked runs)

| pair | diff [95% CI] |
|---|---|
| calpy − tri_fme | +0.165 [+0.131, +0.200] (n=30) |
| calpy − xia | +0.119 [+0.093, +0.145] (n=30) |
| calpy − njs | +0.184 [+0.156, +0.214] (n=29) |
| calpy − bionjs | +0.181 [+0.150, +0.211] (n=29) |
| calpy − mvrs | +0.187 [+0.151, +0.224] (n=28) |
| tri_fme − njs | +0.013 [-0.030, +0.054] (n=29) |

