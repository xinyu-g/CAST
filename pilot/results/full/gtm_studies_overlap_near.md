# CAST then GTM with a study partition from the data (gtm_studies.py, mode ovn)

nFN (true splits missed), mean over datasets; differences paired with 95% bootstrap CI and W/T/L (GTM better / tied / worse). Core = per-study ASTRAL-III trees on single-study taxa only, taxa in several studies placed by CAST's tree. Oracle on random studies uses the random groups (not clades).

| cond | n | taxa in several studies (mean) | exact partition | taxa misassigned (mean) | CAST | ASTRAL-III | ASTRID-SP | GTM data / CAST | GTM core / CAST | GTM oracle / CAST | data − CAST | core − CAST | core − ASTRAL-III | core resolved | core − CAST (nRF) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| c4 f=0.05 | 40 | 12.2 | 20 | 0.97 | 0.195 | 0.187 | 0.317 | 0.195 | 0.179 | 0.173 | -0.001 [-0.014, +0.013] 22/6/12 | -0.016 [-0.023, -0.009] 27/9/4 | -0.008 [-0.022, +0.006] 21/4/15 | 0.982 | -0.026 [-0.034, -0.018] 33/5/2 |
| c4 f=0.1 | 40 | 16.6 | 18 | 1.85 | 0.192 | 0.169 | 0.306 | 0.176 | 0.169 | 0.167 | -0.016 [-0.025, -0.008] 22/10/8 | -0.023 [-0.033, -0.015] 27/10/3 | -0.000 [-0.010, +0.010] 14/7/19 | 0.983 | -0.032 [-0.042, -0.022] 30/7/3 |
| c4 f=0.2 | 40 | 25.1 | 9 | 4.47 | 0.174 | 0.164 | 0.285 | 0.164 | 0.165 | 0.155 | -0.010 [-0.020, +0.002] 23/4/13 | -0.008 [-0.016, -0.002] 17/14/9 | +0.001 [-0.010, +0.013] 19/3/18 | 0.988 | -0.015 [-0.023, -0.007] 24/9/7 |
| c8 f=0.05 | 40 | 19.5 | 11 | 1.65 | 0.265 | 0.277 | 0.367 | 0.260 | 0.255 | 0.248 | -0.005 [-0.016, +0.006] 19/11/10 | -0.010 [-0.019, -0.001] 21/9/10 | -0.022 [-0.035, -0.008] 27/2/11 | 0.967 | -0.027 [-0.039, -0.015] 26/7/7 |
| c8 f=0.1 | 40 | 24.3 | 9 | 2.33 | 0.261 | 0.262 | 0.357 | 0.260 | 0.249 | 0.242 | -0.001 [-0.009, +0.008] 17/10/13 | -0.011 [-0.018, -0.005] 21/11/8 | -0.013 [-0.026, +0.001] 24/5/11 | 0.971 | -0.026 [-0.035, -0.018] 30/5/5 |
| c8 f=0.2 | 40 | 32.4 | 3 | 5.53 | 0.246 | 0.242 | 0.324 | 0.248 | 0.233 | 0.229 | +0.002 [-0.005, +0.010] 12/9/19 | -0.013 [-0.019, -0.007] 25/10/5 | -0.009 [-0.022, +0.003] 21/4/15 | 0.971 | -0.027 [-0.037, -0.019] 31/6/3 |

Assignment: single 19079, distance 5161, backbone_only 0 taxa; unplaced by ASTRAL 0; failed jobs 0.
