# GTM follow-ups (gtm_followup.py)

nFN = fraction of true splits missed (GTM's convex mode can leave polytomies, which nRF under-penalises). Paired differences are means over datasets with 95% bootstrap CI (2000 resamples, seed 0). 40 datasets per condition (2 heights x 10 reps x 2 gene-tree types).

## Oracle grid and better guide (c2, c4, c8)

Mean nFN; rows = constraint trees (estimated oracle-group ASTRAL trees with outgroups pruned, or the true species tree restricted to each group); columns = guide. Last column: GTM − CAST nFN with the CAST guide and estimated constraint trees.

| cond | constraint trees | ASTRID-SP | ASTRID-Cal | CAST | true tree | resolved (CAST guide) | GTM(est, CAST guide) − CAST |
|---|---|---|---|---|---|---|---|
| c2 | est | 0.165 | 0.155 | 0.120 | 0.102 | 0.995 | -0.013 [-0.025, -0.003] |
| c2 | true | 0.077 | 0.069 | 0.026 | 0.000 | 0.995 |  |
| c2 | (methods alone) | 0.260 | 0.217 | 0.134 | 0 | | ASTRAL-III 0.143 |
| c4 | est | 0.245 | 0.232 | 0.182 | 0.105 | 0.980 | -0.024 [-0.037, -0.013] |
| c4 | true | 0.168 | 0.153 | 0.088 | 0.000 | 0.981 |  |
| c4 | (methods alone) | 0.321 | 0.338 | 0.206 | 0 | | ASTRAL-III 0.207 |
| c8 | est | 0.332 | 0.343 | 0.264 | 0.116 | 0.956 | -0.027 [-0.036, -0.018] |
| c8 | true | 0.252 | 0.259 | 0.169 | 0.000 | 0.955 |  |
| c8 | (methods alone) | 0.393 | 0.435 | 0.291 | 0 | | ASTRAL-III 0.300 |

Between-group true edges recovered (fraction), estimated constraint trees:

| cond | ASTRID-SP guide | ASTRID-Cal guide | CAST guide | true guide | CAST alone |
|---|---|---|---|---|---|
| c2 | 0.075 | 0.225 | 0.475 | 1.000 | 0.475 |
| c4 | 0.197 | 0.082 | 0.284 | 0.990 | 0.284 |
| c8 | 0.293 | 0.046 | 0.287 | 0.963 | 0.285 |

## Convexity of centroid subsets in the true species tree

Per condition and starting tree: mean nRF of the start; for subsets of <= 20 taxa, <= 25 taxa and as many subsets as oracle groups (k): % of subsets not convex / % that are clades / mean taxa to remove (greedy upper bound) for a convex partition.

| cond | start | nRF | cap 20 | cap 25 | k = groups | oracle groups |
|---|---|---|---|---|---|---|
| c2 | astrid_sp (n=40) | 0.260 | 64% / 29% / 23.5 | 68% / 27% / 27.6 | 92% / 8% / 33.6 | 0% / 100% / 0.0 |
| c2 | astrid_cal (n=40) | 0.217 | 59% / 32% / 21.5 | 67% / 26% / 26.2 | 92% / 8% / 38.0 |  |
| c2 | njs (n=40) | 0.276 | 76% / 23% / 33.6 | 81% / 18% / 36.4 | 100% / 0% / 40.8 |  |
| c4 | astrid_sp (n=40) | 0.321 | 71% / 22% / 28.4 | 73% / 21% / 32.6 | 84% / 13% / 38.4 | 0% / 75% / 0.0 |
| c4 | astrid_cal (n=40) | 0.338 | 89% / 9% / 49.7 | 93% / 6% / 53.5 | 96% / 3% / 58.5 |  |
| c4 | njs (n=40) | 0.328 | 87% / 13% / 47.7 | 92% / 8% / 52.1 | 99% / 1% / 61.2 |  |
| c8 | astrid_sp (n=40) | 0.393 | 85% / 12% / 29.0 | 86% / 12% / 32.6 | 82% / 15% / 28.9 | 0% / 84% / 0.0 |
| c8 | astrid_cal (n=40) | 0.435 | 99% / 1% / 60.1 | 99% / 1% / 60.9 | 99% / 1% / 59.9 |  |
| c8 | njs (n=27) | 0.500 | 98% / 2% / 51.7 | 98% / 2% / 53.9 | 96% / 3% / 54.4 |  |
| r2 | astrid_sp (n=40) | 0.636 | 93% / 7% / 38.4 | 93% / 7% / 44.3 | 100% / 0% / 41.6 | 100% / 0% / 60.1 |
| r2 | astrid_cal (n=40) | 0.613 | 92% / 8% / 34.6 | 92% / 7% / 37.9 | 98% / 2% / 36.6 |  |
| r2 | njs (n=40) | 0.578 | 92% / 7% / 31.1 | 94% / 5% / 33.1 | 82% / 18% / 31.7 |  |
| r4 | astrid_sp (n=40) | 0.893 | 100% / 0% / 65.2 | 100% / 0% / 66.4 | 99% / 1% / 67.5 | 100% / 0% / 74.3 |
| r4 | astrid_cal (n=40) | 0.885 | 100% / 0% / 60.2 | 100% / 0% / 62.7 | 99% / 1% / 65.7 |  |
| r4 | njs (n=34) | 0.878 | 99% / 1% / 57.2 | 99% / 1% / 58.2 | 99% / 1% / 64.3 |  |
| r8 | astrid_sp (n=40) | 0.947 | 100% / 0% / 71.1 | 100% / 0% / 72.3 | 100% / 0% / 70.6 | 100% / 0% / 76.0 |
| r8 | astrid_cal (n=40) | 0.934 | 100% / 0% / 62.6 | 100% / 0% / 64.0 | 100% / 0% / 64.1 |  |
| r8 | njs (n=35) | 0.939 | 100% / 0% / 60.9 | 100% / 0% / 60.8 | 100% / 0% / 60.7 |  |

By nRF of the starting tree (all conditions and starts pooled, subsets of <= 25 taxa):

| start nRF | trees | % not convex | % clades | taxa to remove |
|---|---|---|---|---|
| 0.0-0.2 | 52 | 49% | 41% | 17.6 |
| 0.2-0.4 | 199 | 86% | 13% | 40.4 |
| 0.4-0.6 | 138 | 95% | 4% | 47.0 |
| 0.6-0.8 | 79 | 95% | 5% | 45.1 |
| 0.8-1.0 | 228 | 100% | 0% | 64.4 |

GTM's bundled example (1000 taxa, guide nRF 0.143): the 14 given subsets 64% / 36% / 207.0; centroid subsets of the guide with <= 120 taxa (13 subsets) 69% / 31% / 291.0.

## Moving taxa between oracle groups (c4, c8)

A fraction p of taxa permuted between groups (p = 1: random groups of the same sizes). Constraint trees without outgroups. Mean nFN of GTM; CAST and ASTRAL-III alone for reference.

| cond | p | % subsets not convex | est / ASTRID-SP | est / CAST | true / ASTRID-SP | true / CAST | GTM(est, CAST) − CAST |
|---|---|---|---|---|---|---|---|
| c4 | 0.0 | 0% | 0.245 | 0.182 | 0.168 | 0.088 | -0.024 [-0.036, -0.014] |
| c4 | 0.05 | 63% | 0.252 | 0.184 | 0.247 | 0.203 | -0.022 [-0.035, -0.011] |
| c4 | 0.1 | 86% | 0.284 | 0.228 | 0.356 | 0.334 | +0.021 [-0.001, +0.044] |
| c4 | 0.2 | 98% | 0.396 | 0.355 | 0.505 | 0.497 | +0.149 [+0.113, +0.181] |
| c4 | 0.4 | 99% | 0.619 | 0.602 | 0.686 | 0.682 | +0.395 [+0.362, +0.429] |
| c4 | 1.0 | 100% | 0.859 | 0.854 | 0.878 | 0.877 | +0.648 [+0.616, +0.680] |
| c4 | CAST 0.206, ASTRAL-III 0.207, ASTRID-SP 0.321 | | | | | | |
| c8 | 0.0 | 0% | 0.331 | 0.264 | 0.252 | 0.169 | -0.027 [-0.036, -0.019] |
| c8 | 0.05 | 45% | 0.334 | 0.266 | 0.325 | 0.272 | -0.025 [-0.034, -0.017] |
| c8 | 0.1 | 70% | 0.354 | 0.283 | 0.445 | 0.405 | -0.008 [-0.017, +0.001] |
| c8 | 0.2 | 90% | 0.385 | 0.320 | 0.569 | 0.558 | +0.030 [+0.015, +0.046] |
| c8 | 0.4 | 99% | 0.496 | 0.442 | 0.762 | 0.758 | +0.151 [+0.116, +0.185] |
| c8 | 1.0 | 100% | 0.776 | 0.761 | 0.946 | 0.945 | +0.470 [+0.439, +0.503] |
| c8 | CAST 0.291, ASTRAL-III 0.300, ASTRID-SP 0.393 | | | | | | |

## Clade variants B and OB: GTM with centroid partition into 8 subsets

| variant | CAST | ASTRAL-III | ASTRID-SP | ASTRID-Cal | GTM / SP | GTM / Cal | GTM/SP − CAST | GTM/SP − ASTRID-SP | taxa ASTRAL could not place (SP, Cal) |
|---|---|---|---|---|---|---|---|---|---|
| B1 (nRF) | 0.259 | 0.334 | 0.220 | 0.221 | 0.239 | 0.256 | -0.020 [-0.039, -0.000] | +0.019 [+0.008, +0.031] | 21, 30 |
| B2 (nRF) | 0.290 | 0.319 | 0.264 | 0.314 | 0.274 | 0.393 | -0.016 [-0.036, +0.004] | +0.010 [-0.000, +0.021] | 45, 153 |
| B3 (nRF) | 0.332 | 0.340 | 0.304 | 0.341 | 0.320 | 0.418 | -0.012 [-0.029, +0.004] | +0.017 [+0.003, +0.031] | 66, 175 |
| OB1 (nRF) | 0.290 | 0.435 | 0.356 | 0.360 | 0.369 | 0.401 | +0.080 [+0.056, +0.102] | +0.013 [+0.000, +0.026] | 73, 72 |
| OB2 (nRF) | 0.382 | 0.503 | 0.487 | 0.505 | 0.534 | 0.576 | +0.152 [+0.122, +0.183] | +0.048 [+0.032, +0.063] | 169, 304 |
| OB3 (nRF) | 0.440 | 0.542 | 0.537 | 0.575 | 0.582 | 0.647 | +0.142 [+0.120, +0.166] | +0.045 [+0.033, +0.058] | 170, 405 |

## Case studies: GTM with centroid subsets of <= 120 taxa

Families monophyletic / genera monophyletic / nRF to the published tree.

| dataset | astral | asteroid | astrid_sp | astrid_cal | cast | gtm_centroid_astrid_sp | gtm_centroid_astrid_cal | subsets (SP) | unplaced (SP, Cal) |
|---|---|---|---|---|---|---|---|---|---|
| pyron_Iguania | 11 / 23 / 0.590 | 12 / 20 / 0.583 | 10 / 20 / 0.597 | 9 / 20 / 0.585 | 12 / 22 / 0.571 | 11 / 23 / 0.583 | 10 / 22 / 0.595 | 5 | 0, 0 |
| pyron_Serpentes | 17 / 78 / 0.609 | 21 / 74 / 0.596 | 17 / 76 / 0.609 | 14 / 70 / 0.635 | 18 / 77 / 0.598 | 18 / 77 / 0.602 | 17 / 80 / 0.601 | 8 | 0, 0 |
| pyron_Squamata | 43 / 203 / 0.593 | 43 / 208 / 0.568 | 44 / 204 / 0.584 | 40 / 193 / 0.609 | 47 / 208 / 0.556 | 42 / 205 / 0.586 | 39 / 197 / 0.597 | 31 | 2, 0 |
| fish_Cichliformes_nuc | 1 / 34 / 0.750 | 1 / 32 / 0.765 | 1 / 30 / 0.763 | 1 / 29 / 0.774 | 1 / 32 / 0.748 | 1 / 35 / 0.765 | 1 / 34 / 0.765 | 6 | 0, 0 |
| fish_Cyprinodontiformes_nuc | 9 / 25 / 0.389 | 9 / 26 / 0.371 | 8 / 22 / 0.406 | 8 / 23 / 0.394 | 9 / 26 / 0.366 | 8 / 25 / 0.389 | 9 / 26 / 0.389 | 2 | 0, 0 |
| fish_Perciformes_nuc | 13 / 40 / 0.688 | 11 / 42 / 0.712 | 10 / 34 / 0.721 | 7 / 29 / 0.731 | 12 / 39 / 0.695 | 11 / 39 / 0.699 | 9 / 37 / 0.704 | 9 | 0, 0 |
| fish_Pleuronectiformes_nuc | 1 / 11 / 0.697 | 2 / 11 / 0.633 | 3 / 12 / 0.661 | 3 / 12 / 0.688 | 3 / 12 / 0.624 | 1 / 11 / 0.697 | 1 / 11 / 0.697 | 1 | 0, 0 |

