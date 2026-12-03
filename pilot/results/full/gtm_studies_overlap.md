# CAST then GTM with a study partition from the data (gtm_studies.py, mode ov)

nFN (true splits missed), mean over datasets; differences paired with 95% bootstrap CI and W/T/L (GTM better / tied / worse). Core = per-study ASTRAL-III trees on single-study taxa only, taxa in several studies placed by CAST's tree. Oracle on random studies uses the random groups (not clades).

| cond | n | taxa in several studies (mean) | exact partition | taxa misassigned (mean) | CAST | ASTRAL-III | ASTRID-SP | GTM data / CAST | GTM core / CAST | GTM oracle / CAST | data − CAST | core − CAST | core − ASTRAL-III | core resolved | core − CAST (nRF) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| c4 f=0.05 | 40 | 12.2 | 19 | 0.85 | 0.195 | 0.207 | 0.344 | 0.176 | 0.170 | 0.161 | -0.019 [-0.031, -0.006] 27/7/6 | -0.024 [-0.034, -0.015] 29/6/5 | -0.037 [-0.056, -0.018] 27/3/10 | 0.976 | -0.036 [-0.047, -0.026] 34/4/2 |
| c4 f=0.1 | 40 | 17.1 | 27 | 0.50 | 0.166 | 0.205 | 0.330 | 0.153 | 0.152 | 0.144 | -0.013 [-0.023, -0.003] 20/14/6 | -0.015 [-0.022, -0.007] 22/13/5 | -0.054 [-0.069, -0.039] 31/5/4 | 0.979 | -0.025 [-0.034, -0.016] 28/10/2 |
| c4 f=0.2 | 40 | 26.1 | 17 | 1.05 | 0.160 | 0.178 | 0.308 | 0.151 | 0.145 | 0.138 | -0.009 [-0.022, +0.003] 22/4/14 | -0.015 [-0.023, -0.007] 22/14/4 | -0.033 [-0.048, -0.019] 27/7/6 | 0.986 | -0.022 [-0.032, -0.013] 28/8/4 |
| c8 f=0.05 | 40 | 19.1 | 3 | 2.92 | 0.308 | 0.331 | 0.410 | 0.310 | 0.289 | 0.270 | +0.002 [-0.011, +0.016] 18/4/18 | -0.019 [-0.030, -0.009] 29/6/5 | -0.042 [-0.063, -0.021] 27/0/13 | 0.933 | -0.053 [-0.067, -0.040] 33/4/3 |
| c8 f=0.1 | 40 | 23.9 | 2 | 3.20 | 0.292 | 0.344 | 0.425 | 0.294 | 0.279 | 0.257 | +0.001 [-0.010, +0.013] 17/7/16 | -0.014 [-0.019, -0.008] 26/10/4 | -0.065 [-0.091, -0.040] 31/0/9 | 0.944 | -0.042 [-0.052, -0.032] 35/3/2 |
| c8 f=0.2 | 40 | 31.6 | 5 | 2.30 | 0.256 | 0.320 | 0.429 | 0.256 | 0.246 | 0.228 | +0.001 [-0.010, +0.011] 14/12/14 | -0.009 [-0.016, -0.003] 22/7/11 | -0.074 [-0.105, -0.039] 32/0/8 | 0.950 | -0.034 [-0.047, -0.023] 31/5/4 |

Assignment: single 19048, distance 5192, backbone_only 0 taxa; unplaced by ASTRAL 0; failed jobs 0.
