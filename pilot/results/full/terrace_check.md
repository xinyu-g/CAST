# Terrace check (terrace_check.py)

Per method and condition: wrong = trees that differ from the true species tree; terrace = wrong trees that
induce the true tree on the taxa of every gene (so the gene trees cannot separate them); share of the
error on terraces = sum of nFN over terrace trees / sum of nFN over all trees; genes differing = mean share
of genes on which a wrong tree and the true tree induce different trees; same as true-start search = wrong
trees with the same restrictions as Asteroid searched from the true tree / wrong trees where that tree
exists. Both gene-tree types pooled.

## njm c2

| method | n | wrong | terrace | share of error on terraces | genes differing | same as true-start search |
|---|---|---|---|---|---|---|
| astral3 | 40 | 39 | 0 | 0.00 | 0.89 | 1 / 39 |
| astral4 | 40 | 40 | 0 | 0.00 | 0.90 | 4 / 40 |
| asteroid | 40 | 40 | 0 | 0.00 | 0.90 | 7 / 40 |
| ast_r0 | 40 | 40 | 0 | 0.00 | 0.97 | 1 / 40 |
| astrid2p | 40 | 40 | 0 | 0.00 | 0.98 | 0 / 40 |
| njs | 40 | 40 | 0 | 0.00 | 0.99 | 0 / 40 |
| bionjs | 40 | 40 | 0 | 0.00 | 1.00 | 0 / 40 |
| mvrs | 40 | 40 | 0 | 0.00 | 1.00 | 0 / 40 |
| ae | 39 | 39 | 0 | 0.00 | 0.99 | 0 / 39 |
| mf | 40 | 40 | 0 | 0.00 | 1.00 | 0 / 40 |
| tri | 40 | 40 | 0 | 0.00 | 0.97 | 0 / 40 |
| astrid_sp | 40 | 40 | 0 | 0.00 | 0.97 | 0 / 40 |
| astrid_cal | 40 | 40 | 0 | 0.00 | 0.99 | 0 / 40 |
| cast_sp | 40 | 40 | 1 | 0.01 | 0.83 | 22 / 40 |
| cast_cal | 40 | 40 | 1 | 0.01 | 0.83 | 28 / 40 |
| cast | 40 | 40 | 1 | 0.01 | 0.82 | 31 / 40 |

## njm c4

| method | n | wrong | terrace | share of error on terraces | genes differing | same as true-start search |
|---|---|---|---|---|---|---|
| astral3 | 40 | 40 | 1 | 0.00 | 0.73 | 3 / 40 |
| astral4 | 40 | 40 | 0 | 0.00 | 0.85 | 0 / 40 |
| asteroid | 40 | 40 | 0 | 0.00 | 0.85 | 1 / 40 |
| ast_r0 | 40 | 40 | 0 | 0.00 | 0.95 | 0 / 40 |
| astrid2p | 40 | 40 | 0 | 0.00 | 0.93 | 0 / 40 |
| njs | 40 | 40 | 0 | 0.00 | 0.99 | 0 / 40 |
| bionjs | 40 | 40 | 0 | 0.00 | 0.98 | 0 / 40 |
| mvrs | 40 | 40 | 0 | 0.00 | 0.98 | 0 / 40 |
| ae | 40 | 40 | 0 | 0.00 | 0.98 | 0 / 40 |
| mf | 40 | 40 | 0 | 0.00 | 0.99 | 0 / 40 |
| tri | 40 | 40 | 0 | 0.00 | 0.88 | 0 / 40 |
| astrid_sp | 40 | 40 | 0 | 0.00 | 0.91 | 0 / 40 |
| astrid_cal | 40 | 40 | 0 | 0.00 | 0.94 | 0 / 40 |
| cast_sp | 40 | 40 | 2 | 0.01 | 0.70 | 19 / 40 |
| cast_cal | 40 | 40 | 2 | 0.01 | 0.70 | 12 / 40 |
| cast | 40 | 40 | 3 | 0.01 | 0.68 | 23 / 40 |

## njm c8

| method | n | wrong | terrace | share of error on terraces | genes differing | same as true-start search |
|---|---|---|---|---|---|---|
| astral3 | 40 | 40 | 0 | 0.00 | 0.72 | 0 / 40 |
| astral4 | 40 | 40 | 0 | 0.00 | 0.86 | 0 / 40 |
| asteroid | 40 | 40 | 0 | 0.00 | 0.76 | 0 / 40 |
| ast_r0 | 40 | 40 | 0 | 0.00 | 0.87 | 0 / 40 |
| astrid2p | 40 | 40 | 0 | 0.00 | 0.89 | 0 / 40 |
| njs | 27 | 27 | 0 | 0.00 | 0.97 | 0 / 27 |
| bionjs | 29 | 29 | 0 | 0.00 | 0.96 | 0 / 29 |
| mvrs | 27 | 27 | 0 | 0.00 | 0.98 | 0 / 27 |
| ae | 40 | 40 | 0 | 0.00 | 0.92 | 0 / 40 |
| mf | 40 | 40 | 0 | 0.00 | 0.98 | 0 / 40 |
| tri | 40 | 40 | 0 | 0.00 | 0.87 | 0 / 40 |
| astrid_sp | 40 | 40 | 0 | 0.00 | 0.86 | 0 / 40 |
| astrid_cal | 40 | 40 | 0 | 0.00 | 0.91 | 0 / 40 |
| cast_sp | 40 | 40 | 2 | 0.02 | 0.63 | 16 / 40 |
| cast_cal | 40 | 40 | 1 | 0.01 | 0.64 | 11 / 40 |
| cast | 40 | 40 | 3 | 0.03 | 0.62 | 20 / 40 |

## njm full

| method | n | wrong | terrace | share of error on terraces | genes differing | same as true-start search |
|---|---|---|---|---|---|---|
| astral3 | 40 | 35 | 0 | 0.00 | 1.00 | - |
| astral4 | 40 | 35 | 0 | 0.00 | 1.00 | - |
| asteroid | 40 | 36 | 0 | 0.00 | 1.00 | - |
| ast_r0 | 40 | 37 | 0 | 0.00 | 1.00 | - |
| astrid2p | 40 | 36 | 0 | 0.00 | 1.00 | - |
| njs | 40 | 37 | 0 | 0.00 | 1.00 | - |
| bionjs | 40 | 37 | 0 | 0.00 | 1.00 | - |
| mvrs | 40 | 37 | 0 | 0.00 | 1.00 | - |
| ae | 40 | 36 | 0 | 0.00 | 1.00 | - |
| mf | 40 | 36 | 0 | 0.00 | 1.00 | - |
| tri | 40 | 36 | 0 | 0.00 | 1.00 | - |
| astrid_sp | 40 | 36 | 0 | 0.00 | 1.00 | - |
| astrid_cal | 40 | 36 | 0 | 0.00 | 1.00 | - |
| cast_sp | 40 | 36 | 0 | 0.00 | 1.00 | - |
| cast_cal | 40 | 36 | 0 | 0.00 | 1.00 | - |
| cast | 40 | 36 | 0 | 0.00 | 1.00 | - |

## njm u2

| method | n | wrong | terrace | share of error on terraces | genes differing | same as true-start search |
|---|---|---|---|---|---|---|
| astral3 | 40 | 39 | 0 | 0.00 | 0.83 | - |
| astral4 | 40 | 39 | 0 | 0.00 | 0.83 | - |
| asteroid | 40 | 38 | 0 | 0.00 | 0.84 | - |
| ast_r0 | 40 | 38 | 0 | 0.00 | 0.84 | - |
| astrid2p | 40 | 38 | 0 | 0.00 | 0.89 | - |
| njs | 40 | 40 | 0 | 0.00 | 0.85 | - |
| bionjs | 40 | 40 | 0 | 0.00 | 0.85 | - |
| mvrs | 40 | 40 | 0 | 0.00 | 0.86 | - |
| ae | 40 | 38 | 0 | 0.00 | 0.89 | - |
| mf | 40 | 38 | 0 | 0.00 | 0.89 | - |
| tri | 40 | 38 | 0 | 0.00 | 0.89 | - |
| astrid_sp | 40 | 38 | 0 | 0.00 | 0.89 | - |
| astrid_cal | 40 | 38 | 0 | 0.00 | 0.89 | - |
| cast_sp | 40 | 38 | 0 | 0.00 | 0.84 | - |
| cast_cal | 40 | 38 | 0 | 0.00 | 0.84 | - |
| cast | 40 | 38 | 0 | 0.00 | 0.84 | - |

## njm_clade B

| method | n | wrong | terrace | share of error on terraces | genes differing | same as true-start search |
|---|---|---|---|---|---|---|
| astral3 | 120 | 120 | 0 | 0.00 | 0.59 | 2 / 120 |
| astral4 | 120 | 120 | 0 | 0.00 | 0.64 | 0 / 120 |
| asteroid | 120 | 120 | 1 | 0.00 | 0.56 | 12 / 120 |
| ast_r0 | 120 | 120 | 0 | 0.00 | 0.64 | 1 / 120 |
| astrid2p | 120 | 120 | 1 | 0.00 | 0.59 | 0 / 120 |
| njs | 99 | 99 | 0 | 0.00 | 0.65 | 0 / 99 |
| bionjs | 98 | 98 | 0 | 0.00 | 0.64 | 0 / 98 |
| mvrs | 85 | 85 | 0 | 0.00 | 0.64 | 0 / 85 |
| ae | 120 | 120 | 0 | 0.00 | 0.62 | 0 / 120 |
| mf | 120 | 120 | 0 | 0.00 | 0.72 | 0 / 120 |
| tri | 120 | 120 | 0 | 0.00 | 0.66 | 0 / 120 |
| astrid_sp | 120 | 120 | 0 | 0.00 | 0.59 | 0 / 120 |
| astrid_cal | 120 | 120 | 1 | 0.00 | 0.61 | 0 / 120 |
| cast_sp | 120 | 120 | 3 | 0.00 | 0.54 | 58 / 120 |
| cast_cal | 120 | 120 | 3 | 0.01 | 0.54 | 48 / 120 |
| cast | 120 | 120 | 3 | 0.01 | 0.54 | 61 / 120 |

## njm_clade O

| method | n | wrong | terrace | share of error on terraces | genes differing | same as true-start search |
|---|---|---|---|---|---|---|
| astral3 | 40 | 40 | 0 | 0.00 | 0.63 | 0 / 40 |
| astral4 | 40 | 40 | 0 | 0.00 | 0.60 | 0 / 40 |
| asteroid | 40 | 39 | 0 | 0.00 | 0.54 | 6 / 39 |
| ast_r0 | 40 | 40 | 0 | 0.00 | 0.56 | 0 / 40 |
| astrid2p | 40 | 40 | 0 | 0.00 | 0.62 | 0 / 40 |
| njs | 40 | 40 | 0 | 0.00 | 0.65 | 0 / 40 |
| bionjs | 40 | 40 | 0 | 0.00 | 0.67 | 0 / 40 |
| mvrs | 40 | 40 | 0 | 0.00 | 0.61 | 0 / 40 |
| ae | 40 | 40 | 0 | 0.00 | 0.59 | 0 / 40 |
| mf | 40 | 40 | 0 | 0.00 | 0.64 | 0 / 40 |
| tri | 40 | 40 | 0 | 0.00 | 0.60 | 0 / 40 |
| astrid_sp | 40 | 40 | 0 | 0.00 | 0.61 | 0 / 40 |
| astrid_cal | 40 | 40 | 0 | 0.00 | 0.61 | 0 / 40 |
| cast_sp | 40 | 39 | 0 | 0.00 | 0.54 | 4 / 39 |
| cast_cal | 40 | 39 | 0 | 0.00 | 0.54 | 5 / 39 |
| cast | 40 | 39 | 0 | 0.00 | 0.53 | 5 / 39 |

## njm_clade OB

| method | n | wrong | terrace | share of error on terraces | genes differing | same as true-start search |
|---|---|---|---|---|---|---|
| astral3 | 120 | 120 | 0 | 0.00 | 0.70 | 0 / 120 |
| astral4 | 119 | 118 | 0 | 0.00 | 0.68 | 0 / 118 |
| asteroid | 120 | 120 | 1 | 0.00 | 0.58 | 10 / 120 |
| ast_r0 | 120 | 120 | 0 | 0.00 | 0.69 | 0 / 120 |
| astrid2p | 120 | 120 | 0 | 0.00 | 0.72 | 0 / 120 |
| njs | 116 | 116 | 0 | 0.00 | 0.76 | 0 / 116 |
| bionjs | 116 | 116 | 0 | 0.00 | 0.77 | 0 / 116 |
| mvrs | 111 | 111 | 0 | 0.00 | 0.74 | 0 / 111 |
| ae | 120 | 120 | 0 | 0.00 | 0.73 | 0 / 120 |
| mf | 120 | 120 | 0 | 0.00 | 0.80 | 0 / 120 |
| tri | 120 | 120 | 0 | 0.00 | 0.72 | 0 / 120 |
| astrid_sp | 120 | 120 | 0 | 0.00 | 0.72 | 0 / 120 |
| astrid_cal | 120 | 120 | 0 | 0.00 | 0.74 | 0 / 120 |
| cast_sp | 120 | 118 | 3 | 0.00 | 0.57 | 19 / 118 |
| cast_cal | 120 | 118 | 4 | 0.01 | 0.58 | 18 / 118 |
| cast | 120 | 118 | 4 | 0.01 | 0.57 | 21 / 118 |

## njm_frag f25

| method | n | wrong | terrace | share of error on terraces | genes differing | same as true-start search |
|---|---|---|---|---|---|---|
| astral3 | 40 | 39 | 0 | 0.00 | 0.89 | - |
| astral4 | 40 | 39 | 0 | 0.00 | 0.89 | - |
| asteroid | 40 | 40 | 1 | 0.00 | 0.84 | - |
| ast_r0 | 40 | 39 | 0 | 0.00 | 0.86 | - |
| astrid2p | 40 | 40 | 1 | 0.00 | 0.87 | - |
| njs | 40 | 40 | 0 | 0.00 | 0.90 | - |
| bionjs | 40 | 40 | 0 | 0.00 | 0.89 | - |
| mvrs | 40 | 40 | 0 | 0.00 | 0.84 | - |
| ae | 40 | 40 | 0 | 0.00 | 0.92 | - |
| mf | 40 | 40 | 0 | 0.00 | 0.89 | - |
| tri | 40 | 40 | 1 | 0.00 | 0.89 | - |
| astrid_sp | 40 | 40 | 1 | 0.00 | 0.89 | - |
| astrid_cal | 40 | 40 | 1 | 0.00 | 0.89 | - |
| cast_sp | 40 | 40 | 1 | 0.00 | 0.84 | - |
| cast_cal | 40 | 40 | 1 | 0.00 | 0.84 | - |
| cast | 40 | 40 | 1 | 0.00 | 0.84 | - |

## njm_frag f50

| method | n | wrong | terrace | share of error on terraces | genes differing | same as true-start search |
|---|---|---|---|---|---|---|
| astral3 | 40 | 40 | 0 | 0.00 | 0.79 | - |
| astral4 | 40 | 40 | 2 | 0.01 | 0.78 | - |
| asteroid | 40 | 40 | 2 | 0.02 | 0.79 | - |
| ast_r0 | 40 | 40 | 3 | 0.03 | 0.79 | - |
| astrid2p | 40 | 40 | 0 | 0.00 | 0.93 | - |
| njs | 40 | 40 | 0 | 0.00 | 0.87 | - |
| bionjs | 40 | 40 | 2 | 0.02 | 0.85 | - |
| mvrs | 40 | 40 | 4 | 0.03 | 0.78 | - |
| ae | 40 | 40 | 0 | 0.00 | 0.94 | - |
| mf | 40 | 40 | 0 | 0.00 | 0.92 | - |
| tri | 40 | 40 | 0 | 0.00 | 0.93 | - |
| astrid_sp | 40 | 40 | 0 | 0.00 | 0.93 | - |
| astrid_cal | 40 | 40 | 0 | 0.00 | 0.95 | - |
| cast_sp | 40 | 40 | 4 | 0.04 | 0.78 | - |
| cast_cal | 40 | 40 | 4 | 0.03 | 0.79 | - |
| cast | 40 | 40 | 4 | 0.03 | 0.79 | - |

## njm_frag f75

| method | n | wrong | terrace | share of error on terraces | genes differing | same as true-start search |
|---|---|---|---|---|---|---|
| astral3 | 40 | 40 | 0 | 0.00 | 0.79 | - |
| astral4 | 40 | 40 | 1 | 0.01 | 0.82 | - |
| asteroid | 40 | 40 | 2 | 0.03 | 0.75 | - |
| ast_r0 | 40 | 40 | 2 | 0.03 | 0.75 | - |
| astrid2p | 40 | 40 | 0 | 0.00 | 0.97 | - |
| njs | 40 | 40 | 0 | 0.00 | 0.89 | - |
| bionjs | 40 | 40 | 0 | 0.00 | 0.84 | - |
| mvrs | 40 | 40 | 0 | 0.00 | 0.81 | - |
| ae | 40 | 40 | 0 | 0.00 | 0.95 | - |
| mf | 40 | 40 | 0 | 0.00 | 0.95 | - |
| tri | 40 | 40 | 0 | 0.00 | 0.88 | - |
| astrid_sp | 40 | 40 | 0 | 0.00 | 0.88 | - |
| astrid_cal | 40 | 40 | 0 | 0.00 | 0.95 | - |
| cast_sp | 40 | 40 | 1 | 0.02 | 0.75 | - |
| cast_cal | 40 | 40 | 1 | 0.02 | 0.75 | - |
| cast | 40 | 40 | 1 | 0.02 | 0.75 | - |

## njm_rand r2

| method | n | wrong | terrace | share of error on terraces | genes differing | same as true-start search |
|---|---|---|---|---|---|---|
| astral3 | 40 | 40 | 0 | 0.00 | 0.85 | - |
| astral4 | 40 | 40 | 1 | 0.01 | 0.83 | - |
| asteroid | 40 | 40 | 2 | 0.03 | 0.80 | - |
| ast_r0 | 40 | 40 | 0 | 0.00 | 0.96 | - |
| astrid2p | 40 | 40 | 0 | 0.00 | 0.97 | - |
| njs | 40 | 40 | 0 | 0.00 | 0.95 | - |
| bionjs | 40 | 40 | 0 | 0.00 | 0.97 | - |
| mvrs | 40 | 40 | 0 | 0.00 | 0.95 | - |
| ae | 40 | 40 | 0 | 0.00 | 0.99 | - |
| mf | 40 | 40 | 0 | 0.00 | 0.98 | - |
| tri | 40 | 40 | 0 | 0.00 | 0.97 | - |
| astrid_sp | 40 | 40 | 0 | 0.00 | 0.97 | - |
| astrid_cal | 40 | 40 | 0 | 0.00 | 0.96 | - |
| cast_sp | 40 | 40 | 3 | 0.07 | 0.79 | - |
| cast_cal | 40 | 40 | 2 | 0.04 | 0.81 | - |
| cast | 40 | 40 | 3 | 0.07 | 0.79 | - |

## njm_rand r4

| method | n | wrong | terrace | share of error on terraces | genes differing | same as true-start search |
|---|---|---|---|---|---|---|
| astral3 | 40 | 40 | 1 | 0.03 | 0.84 | - |
| astral4 | 40 | 40 | 0 | 0.00 | 0.87 | - |
| asteroid | 40 | 40 | 2 | 0.04 | 0.79 | - |
| ast_r0 | 40 | 40 | 0 | 0.00 | 0.94 | - |
| astrid2p | 40 | 40 | 0 | 0.00 | 0.96 | - |
| njs | 34 | 34 | 0 | 0.00 | 0.93 | - |
| bionjs | 40 | 40 | 0 | 0.00 | 0.93 | - |
| mvrs | 39 | 39 | 0 | 0.00 | 0.92 | - |
| ae | 40 | 40 | 0 | 0.00 | 0.96 | - |
| mf | 40 | 40 | 0 | 0.00 | 0.98 | - |
| tri | 40 | 40 | 0 | 0.00 | 0.95 | - |
| astrid_sp | 40 | 40 | 0 | 0.00 | 0.95 | - |
| astrid_cal | 40 | 40 | 0 | 0.00 | 0.98 | - |
| cast_sp | 40 | 40 | 3 | 0.07 | 0.76 | - |
| cast_cal | 40 | 40 | 3 | 0.08 | 0.75 | - |
| cast | 40 | 40 | 4 | 0.10 | 0.74 | - |

## njm_rand r8

| method | n | wrong | terrace | share of error on terraces | genes differing | same as true-start search |
|---|---|---|---|---|---|---|
| astral3 | 40 | 40 | 0 | 0.00 | 0.85 | - |
| astral4 | 40 | 40 | 0 | 0.00 | 0.92 | - |
| asteroid | 40 | 40 | 0 | 0.00 | 0.76 | - |
| ast_r0 | 40 | 40 | 0 | 0.00 | 0.89 | - |
| astrid2p | 40 | 40 | 0 | 0.00 | 0.94 | - |
| njs | 35 | 35 | 0 | 0.00 | 0.92 | - |
| bionjs | 36 | 36 | 0 | 0.00 | 0.92 | - |
| mvrs | 33 | 33 | 0 | 0.00 | 0.91 | - |
| ae | 40 | 40 | 0 | 0.00 | 0.95 | - |
| mf | 40 | 40 | 0 | 0.00 | 0.98 | - |
| tri | 40 | 40 | 0 | 0.00 | 0.92 | - |
| astrid_sp | 40 | 40 | 0 | 0.00 | 0.93 | - |
| astrid_cal | 40 | 40 | 0 | 0.00 | 0.94 | - |
| cast_sp | 40 | 40 | 0 | 0.00 | 0.74 | - |
| cast_cal | 40 | 40 | 0 | 0.00 | 0.71 | - |
| cast | 40 | 40 | 0 | 0.00 | 0.71 | - |

