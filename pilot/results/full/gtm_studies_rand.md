# CAST then GTM with a study partition from the data (gtm_studies.py, mode r)

nFN (true splits missed), mean over datasets; differences paired with 95% bootstrap CI and W/T/L (GTM better / tied / worse). Core = per-study ASTRAL-III trees on single-study taxa only, taxa in several studies placed by CAST's tree. Oracle on random studies uses the random groups (not clades).

| cond | n | taxa in several studies (mean) | exact partition | taxa misassigned (mean) | CAST | ASTRAL-III | ASTRID-SP | GTM data / CAST | GTM core / CAST | GTM oracle / CAST | data − CAST | core − CAST | core − ASTRAL-III | core resolved | core − CAST (nRF) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| r2 | 40 | 4.0 | 1 | 2.30 | 0.571 | 0.582 | 0.636 | 0.638 | 0.618 | 0.634 | +0.067 [+0.055, +0.079] 1/1/38 | +0.047 [+0.035, +0.060] 2/4/34 | +0.036 [+0.027, +0.046] 1/7/32 | 0.989 | +0.042 [+0.029, +0.054] 6/0/34 |
| r4 | 40 | 7.7 | 0 | 4.08 | 0.877 | 0.890 | 0.893 | 0.897 | 0.888 | 0.896 | +0.020 [+0.013, +0.028] 4/8/28 | +0.010 [+0.006, +0.014] 5/9/26 | -0.002 [-0.007, +0.002] 13/16/11 | 0.947 | -0.016 [-0.020, -0.012] 35/1/4 |
| r8 | 40 | 14.7 | 0 | 7.72 | 0.935 | 0.939 | 0.947 | 0.947 | 0.940 | 0.950 | +0.012 [+0.008, +0.016] 3/8/29 | +0.006 [+0.003, +0.009] 5/17/18 | +0.002 [-0.003, +0.006] 14/11/15 | 0.854 | -0.067 [-0.071, -0.064] 40/0/0 |

Assignment: single 11072, distance 1048, backbone_only 0 taxa; unplaced by ASTRAL 0; failed jobs 0.
