# cast.py --studies on the Upham et al. 2019 mammal loci labelled by study (upham_studies.py)

Families / genera (>= 2 species) recovered as monophyletic. "common" = all trees restricted to the taxa in the split genes. locus = original per-locus gene trees (upham_cast.py); split = one gene tree per (locus fragment, study); refined_hybrid = per-locus CAST refined with the split genes.

| order | taxa (split) | split genes | studies | groups (common fam / gen) | cast_locus | astral_locus | refined_hybrid | cast_split | astral_split | refined_split |
|---|---|---|---|---|---|---|---|---|---|---|
| PRIMATES | 208 (198) | 92 | 21 | 15 / 44 | 14 / 36 | 12 / 35 | 9 / 30 | 8 / 24 | 5 / 22 | 5 / 23 |
| CARNIVORA | 204 (200) | 125 | 24 | 13 / 36 | 13 / 18 | 13 / 17 | 10 / 15 | 6 / 9 | 2 / 7 | 6 / 9 |
| CETARTIODACTYLA | 101 (94) | 90 | 19 | 15 / 17 | 14 / 7 | 14 / 7 | 13 / 6 | 0 / 0 | 0 / 1 | 0 / 0 |
| CHIROPTERA | 513 (502) | 134 | 45 | 14 / 82 | 11 / 45 | 11 / 48 | 8 / 36 | 1 / 18 | 2 / 17 | 1 / 17 |

On each tree's own taxa (families, genera monophyletic / total):

| order | cast_locus | astral_locus | refined_hybrid | cast_split | astral_split | refined_split |
|---|---|---|---|---|---|---|
| PRIMATES | 13/15, 36/45 (208 taxa) | 11/15, 35/45 (208 taxa) | 8/15, 30/45 (208 taxa) | 8/15, 24/44 (198 taxa) | 5/15, 22/44 (198 taxa) | 5/15, 23/44 (198 taxa) |
| CARNIVORA | 13/13, 19/37 (204 taxa) | 13/13, 18/37 (204 taxa) | 10/13, 16/37 (204 taxa) | 6/13, 9/36 (200 taxa) | 2/13, 7/36 (200 taxa) | 6/13, 9/36 (200 taxa) |
| CETARTIODACTYLA | 15/16, 7/17 (101 taxa) | 15/16, 7/17 (101 taxa) | 14/16, 6/17 (101 taxa) | 0/15, 0/17 (94 taxa) | 0/15, 1/17 (94 taxa) | 0/15, 0/17 (94 taxa) |
| CHIROPTERA | 11/14, 47/84 (513 taxa) | 11/14, 50/84 (513 taxa) | 8/14, 38/84 (513 taxa) | 1/14, 18/82 (502 taxa) | 2/14, 17/82 (502 taxa) | 1/14, 17/82 (502 taxa) |

Refinement details and labels:

- PRIMATES: labels {'gene+accession': 2049, 'RefSeq backbone': 272, 'unlabelled': 3}; genes per study (top 10) [27, 15, 11, 7, 6, 4, 4, 3, 2, 2]; nRF refined vs CAST: hybrid 0.273, split 0.236; hybrid {'used': True, 'studies': 20, 'core_sizes': [82, 4, 4, 3, 3, 2, 2, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0], 'shared': 94, 'guide_only': 10, 'unplaced_by_astral': 0, 'resolved_gtm': 0.9122, 'resolved_compatible': 0.9317, 'resolved_final': 1.0}; split {'used': True, 'studies': 20, 'core_sizes': [82, 4, 4, 3, 3, 2, 2, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0], 'shared': 94, 'guide_only': 0, 'unplaced_by_astral': 0, 'resolved_gtm': 0.9077, 'resolved_compatible': 0.9179, 'resolved_final': 1.0}
- CARNIVORA: labels {'gene+accession': 1484, 'RefSeq backbone': 137, 'unlabelled': 4}; genes per study (top 10) [23, 18, 12, 9, 9, 6, 6, 6, 5, 5]; nRF refined vs CAST: hybrid 0.239, split 0.228; hybrid {'used': True, 'studies': 23, 'core_sizes': [20, 18, 17, 9, 7, 5, 3, 2, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], 'shared': 114, 'guide_only': 4, 'unplaced_by_astral': 0, 'resolved_gtm': 0.9453, 'resolved_compatible': 0.9552, 'resolved_final': 1.0}; split {'used': True, 'studies': 23, 'core_sizes': [20, 18, 17, 9, 7, 5, 3, 2, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], 'shared': 114, 'guide_only': 0, 'unplaced_by_astral': 0, 'resolved_gtm': 0.9086, 'resolved_compatible': 0.9239, 'resolved_final': 1.0}
- CETARTIODACTYLA: labels {'gene+accession': 726, 'RefSeq backbone': 337, 'unlabelled': 5}; genes per study (top 10) [27, 27, 12, 5, 2, 2, 2, 2, 1, 1]; nRF refined vs CAST: hybrid 0.082, split 0.044; hybrid {'used': True, 'studies': 18, 'core_sizes': [6, 5, 4, 3, 3, 2, 2, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0], 'shared': 62, 'guide_only': 7, 'unplaced_by_astral': 2, 'resolved_gtm': 0.8571, 'resolved_compatible': 0.9592, 'resolved_final': 1.0}; split {'used': True, 'studies': 18, 'core_sizes': [6, 5, 4, 3, 3, 2, 2, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0], 'shared': 62, 'guide_only': 0, 'unplaced_by_astral': 2, 'resolved_gtm': 0.9011, 'resolved_compatible': 0.978, 'resolved_final': 1.0}
- CHIROPTERA: labels {'gene+accession': 1939, 'RefSeq backbone': 140, 'unlabelled': 7}; genes per study (top 10) [26, 15, 13, 9, 5, 5, 4, 4, 4, 3]; nRF refined vs CAST: hybrid 0.510, split 0.345; hybrid {'used': True, 'studies': 44, 'core_sizes': [44, 27, 27, 24, 21, 17, 16, 13, 12, 10, 9, 9, 8, 8, 8, 7, 7, 7, 7, 6, 4, 4, 4, 4, 4, 3, 2, 2, 2, 2, 2, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], 'shared': 179, 'guide_only': 11, 'unplaced_by_astral': 0, 'resolved_gtm': 0.8176, 'resolved_compatible': 0.8353, 'resolved_final': 1.0}; split {'used': True, 'studies': 44, 'core_sizes': [44, 27, 27, 24, 21, 17, 16, 13, 12, 10, 9, 9, 8, 8, 8, 7, 7, 7, 7, 6, 4, 4, 4, 4, 4, 3, 2, 2, 2, 2, 2, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], 'shared': 179, 'guide_only': 0, 'unplaced_by_astral': 0, 'resolved_gtm': 0.8577, 'resolved_compatible': 0.8657, 'resolved_final': 1.0}
