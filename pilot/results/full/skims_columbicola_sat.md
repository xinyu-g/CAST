# Experiment 3: saturation masking of the Columbicola skim matrix (61 taxa)

sat10/20/30 mask the largest observed distances, which is what saturation does; uni10/20/30 mask the same number of cells at random. Scores against the ASTRAL tree of 977 genes.

## Mean nRF

| cond | missing | njs | bionjs | mvrs | calpy | xia | tri_fme |
|---|---|---|---|---|---|---|---|
| base | 0.000 | 0.086 | 0.069 | 0.069 | 0.086 | 0.086 | 0.086 |
| sat10 | 0.100 | 0.086 | 0.069 | 0.121 | 0.293 | 0.586 | 0.155 |
| uni10 | 0.100 | 0.114 | 0.103 | 0.107 | 0.228 | 0.893 | 0.355 |
| sat20 | 0.200 | 0.172 | 0.155 | 0.155 | 0.328 | 0.759 | 0.207 |
| uni20 | 0.200 | 0.200 | 0.189 | 0.186 | 0.396 | 0.990 | 0.503 |
| sat30 | 0.300 | 0.155 | 0.155 | 0.155 | 0.345 | 0.741 | 0.190 |
| uni30 | 0.300 | 0.221 | 0.203 | 0.207 | 0.507 | 0.993 | 0.603 |

## Mean nQD

| cond | missing | njs | bionjs | mvrs | calpy | xia | tri_fme |
|---|---|---|---|---|---|---|---|
| base | 0.000 | 0.092 | 0.027 | 0.027 | 0.096 | 0.096 | 0.096 |
| sat10 | 0.100 | 0.093 | 0.027 | 0.110 | 0.266 | 0.388 | 0.082 |
| uni10 | 0.100 | 0.080 | 0.041 | 0.041 | 0.085 | 0.610 | 0.213 |
| sat20 | 0.200 | 0.118 | 0.116 | 0.063 | 0.306 | 0.462 | 0.127 |
| uni20 | 0.200 | 0.100 | 0.059 | 0.059 | 0.119 | 0.661 | 0.230 |
| sat30 | 0.300 | 0.097 | 0.097 | 0.097 | 0.426 | 0.364 | 0.126 |
| uni30 | 0.300 | 0.090 | 0.056 | 0.056 | 0.178 | 0.670 | 0.370 |

## Saturation mask minus uniform mask of the same size (nRF)

Positive = masking the largest distances hurts more than masking at random.

| method | 10% | 20% | 30% |
|---|---|---|---|
| njs | -0.028 | -0.028 | -0.066 |
| bionjs | -0.034 | -0.034 | -0.048 |
| mvrs | +0.014 | -0.031 | -0.052 |
| calpy | +0.065 | -0.068 | -0.162 |
| xia | -0.307 | -0.231 | -0.252 |
| tri_fme | -0.200 | -0.296 | -0.413 |

