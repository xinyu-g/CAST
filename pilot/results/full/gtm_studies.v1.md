# CAST then GTM with a study partition from the data (gtm_studies.py)

nFN (true splits missed), mean over 40 datasets per condition; differences paired with 95% bootstrap CI.

| cond | exact partition | taxa misassigned (mean) | CAST | ASTRAL-III | GTM data / CAST guide | GTM oracle / CAST guide | GTM data / ASTRID-SP | GTM data/CAST − CAST | GTM data/CAST − ASTRAL-III | resolved |
|---|---|---|---|---|---|---|---|---|---|---|
| c2 | 28/40 | 0.35 | 0.134 | 0.143 | 0.130 | 0.120 | 0.171 | -0.004 [-0.015, +0.006] 15/8/17 | -0.013 [-0.027, +0.001] 25/4/11 | 0.994 |
| c4 | 15/40 | 1.00 | 0.206 | 0.207 | 0.200 | 0.182 | 0.259 | -0.006 [-0.022, +0.008] 20/8/12 | -0.007 [-0.026, +0.011] 22/2/16 | 0.978 |
| c8 | 8/40 | 2.17 | 0.291 | 0.300 | 0.289 | 0.264 | 0.348 | -0.002 [-0.013, +0.009] 19/7/14 | -0.012 [-0.032, +0.008] 25/1/14 | 0.950 |

Assignment: single 11042, distance 1078, backbone_only 0 taxa; unplaced by ASTRAL 0; failed jobs 0.
nRF, GTM data / CAST guide − CAST: c2 -0.007, c4 -0.017, c8 -0.028
