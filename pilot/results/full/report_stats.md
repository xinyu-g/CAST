# Report statistics (report_stats.py)

## Family 1: study combination, 200 genes, c2-c8 pooled

- CAST − ASTRAL-III: -0.008 [-0.018, +0.002] n=120 W/T/L 65/9/46 p_holm=0.3885
- CAST − ASTRAL-IV: -0.175 [-0.200, -0.151] n=120 W/T/L 104/4/12 p_holm=0.0022
- CAST − Asteroid (random starts): -0.242 [-0.268, -0.216] n=120 W/T/L 112/6/2 p_holm=0.0022
- CAST − Asteroid (own start): -0.535 [-0.565, -0.502] n=120 W/T/L 119/1/0 p_holm=0.0022
- CAST − SP-tree: -0.114 [-0.123, -0.105] n=120 W/T/L 117/1/2 p_holm=0.0022
- CAST − Cal-tree: -0.120 [-0.130, -0.109] n=120 W/T/L 119/1/0 p_holm=0.0022
- SP-tree − ASTRID-2: -0.082 [-0.098, -0.064] n=120 W/T/L 94/3/23 p_holm=0.0022
- SP-tree − NJ*: -0.030 [-0.042, -0.017] n=107 W/T/L 65/6/36 p_holm=0.0022
- SP-tree − BioNJ*: -0.030 [-0.044, -0.017] n=109 W/T/L 65/7/37 p_holm=0.0022
- SP-tree − MVR*: -0.030 [-0.042, -0.017] n=107 W/T/L 66/5/36 p_holm=0.0022
- SP-tree − AE: -0.021 [-0.033, -0.009] n=119 W/T/L 73/8/38 p_holm=0.0065
- SP-tree − MF: -0.241 [-0.262, -0.217] n=120 W/T/L 116/1/3 p_holm=0.0022
- SP-tree − triangle fill: -0.006 [-0.015, +0.004] n=120 W/T/L 66/19/35 p_holm=0.5260
- Cal-tree − ASTRID-2: -0.077 [-0.093, -0.061] n=120 W/T/L 90/6/24 p_holm=0.0022
- Cal-tree − NJ*: -0.029 [-0.041, -0.017] n=107 W/T/L 69/7/31 p_holm=0.0022
- Cal-tree − BioNJ*: -0.028 [-0.041, -0.016] n=109 W/T/L 69/4/36 p_holm=0.0022
- Cal-tree − MVR*: -0.030 [-0.043, -0.018] n=107 W/T/L 69/5/33 p_holm=0.0022
- Cal-tree − AE: -0.014 [-0.024, -0.004] n=119 W/T/L 66/8/45 p_holm=0.0360
- Cal-tree − MF: -0.235 [-0.253, -0.217] n=120 W/T/L 118/0/2 p_holm=0.0022
- Cal-tree − triangle fill: -0.000 [-0.013, +0.011] n=120 W/T/L 53/10/57 p_holm=0.9350
- CAST-SP − CAST-Cal: -0.021 [-0.032, -0.010] n=120 W/T/L 64/23/33 p_holm=0.0022
- ASTRAL-IV − ASTRAL-III: +0.167 [+0.144, +0.191] n=120 W/T/L 15/2/103 p_holm=0.0022

## Gaps to ASTRAL-III (mean nRF difference), 200 genes

{"full": {"astrid2p": 0.0064, "calfill": 0.0064, "cast": 0.0064}, "u2": {"astrid2p": 0.0329, "calfill": 0.0339, "cast": 0.0117}, "c2": {"astrid2p": 0.1786, "calfill": 0.0735, "cast": -0.0066}, "c4": {"astrid2p": 0.223, "calfill": 0.1283, "cast": 0.0003}, "c8": {"astrid2p": 0.1653, "calfill": 0.1347, "cast": -0.0166}}

## Increase with c, 200 genes

{"astral": {"c4-c2": 0.0661, "c8-c4": 0.0908}, "cast": {"c4-c2": 0.073, "c8-c4": 0.074}, "astrid2p": {"c4-c2": 0.1104, "c8-c4": 0.0332}, "calfill": {"c4-c2": 0.1209, "c8-c4": 0.0972}, "spfill": {"c4-c2": 0.0615, "c8-c4": 0.0712}, "njs": {"c4-c2": 0.0515, "c8-c4": 0.1489}, "asteroid": {"c4-c2": 0.2811, "c8-c4": 0.1546}}

## Family 2: CAST − ASTRAL-III by number of genes

- 200 est c2: CAST − ASTRAL-III: -0.005 [-0.029, +0.024] n=20 W/T/L 12/2/6 p_holm=1.0000
- 200 est c4: CAST − ASTRAL-III: +0.010 [-0.009, +0.030] n=20 W/T/L 6/2/12 p_holm=1.0000
- 200 est c8: CAST − ASTRAL-III: -0.021 [-0.042, -0.001] n=20 W/T/L 12/1/7 p_holm=1.0000
- 200 true c2: CAST − ASTRAL-III: -0.009 [-0.026, +0.010] n=20 W/T/L 11/2/7 p_holm=1.0000
- 200 true c4: CAST − ASTRAL-III: -0.010 [-0.041, +0.022] n=20 W/T/L 13/1/6 p_holm=1.0000
- 200 true c8: CAST − ASTRAL-III: -0.012 [-0.036, +0.010] n=20 W/T/L 11/1/8 p_holm=1.0000
- 200 both c2-c8: CAST − ASTRAL-III: -0.008 [-0.018, +0.002] n=120 W/T/L 65/9/46 p_holm=1.0000
- 500 est c2: CAST − ASTRAL-III: -0.006 [-0.029, +0.018] n=20 W/T/L 10/2/8 p_holm=1.0000
- 500 est c4: CAST − ASTRAL-III: -0.003 [-0.021, +0.018] n=20 W/T/L 11/1/8 p_holm=1.0000
- 500 est c8: CAST − ASTRAL-III: -0.034 [-0.057, -0.012] n=20 W/T/L 13/2/5 p_holm=0.1904
- 500 true c2: CAST − ASTRAL-III: -0.000 [-0.033, +0.037] n=20 W/T/L 10/1/9 p_holm=1.0000
- 500 true c4: CAST − ASTRAL-III: -0.039 [-0.060, -0.016] n=20 W/T/L 14/0/6 p_holm=0.0627
- 500 true c8: CAST − ASTRAL-III: -0.028 [-0.055, -0.001] n=20 W/T/L 15/0/5 p_holm=0.9839
- 500 both c2-c8: CAST − ASTRAL-III: -0.018 [-0.029, -0.008] n=120 W/T/L 73/6/41 p_holm=0.0280
- 1000 est c2: CAST − ASTRAL-III: -0.011 [-0.036, +0.017] n=20 W/T/L 10/0/10 p_holm=1.0000
- 1000 est c4: CAST − ASTRAL-III: -0.016 [-0.037, +0.005] n=20 W/T/L 11/2/7 p_holm=1.0000
- 1000 est c8: CAST − ASTRAL-III: -0.011 [-0.033, +0.011] n=20 W/T/L 10/2/8 p_holm=1.0000
- 1000 true c2: CAST − ASTRAL-III: -0.008 [-0.035, +0.024] n=20 W/T/L 10/5/5 p_holm=1.0000
- 1000 true c4: CAST − ASTRAL-III: -0.028 [-0.049, -0.008] n=20 W/T/L 12/1/7 p_holm=0.3312
- 1000 true c8: CAST − ASTRAL-III: -0.039 [-0.063, -0.014] n=20 W/T/L 15/0/5 p_holm=0.1710
- 1000 both c2-c8: CAST − ASTRAL-III: -0.019 [-0.029, -0.009] n=120 W/T/L 68/10/42 p_holm=0.0126

## Family 3: other patterns

- rand r2: CAST − ASTRAL-III: -0.011 [-0.021, -0.002] n=40 W/T/L 24/3/13 p_holm=1.0000
- rand r2: CAST − ASTRAL-IV: -0.023 [-0.036, -0.009] n=40 W/T/L 31/1/8 p_holm=0.0645
- rand r2: CAST − Asteroid (random starts): -0.002 [-0.015, +0.011] n=40 W/T/L 21/0/19 p_holm=1.0000
- rand r2: CAST − Asteroid (own start): -0.072 [-0.097, -0.047] n=40 W/T/L 31/2/7 p_holm=0.0126
- rand r2: CAST − ASTRID-2: -0.051 [-0.061, -0.041] n=40 W/T/L 35/4/1 p_holm=0.0126
- rand r2: CAST − NJ*: -0.007 [-0.017, +0.002] n=40 W/T/L 23/5/12 p_holm=1.0000
- rand r2: CAST − BioNJ*: -0.010 [-0.020, +0.000] n=40 W/T/L 22/4/14 p_holm=1.0000
- rand r2: CAST − MVR*: -0.004 [-0.013, +0.006] n=40 W/T/L 17/6/17 p_holm=1.0000
- rand r2: CAST − AE: -0.043 [-0.054, -0.032] n=40 W/T/L 35/1/4 p_holm=0.0126
- rand r2: CAST − MF: -0.011 [-0.025, +0.005] n=40 W/T/L 25/2/13 p_holm=1.0000
- rand r2: CAST − triangle fill: -0.065 [-0.076, -0.055] n=40 W/T/L 39/1/0 p_holm=0.0126
- rand r2: CAST − SP-tree: -0.066 [-0.078, -0.054] n=40 W/T/L 40/0/0 p_holm=0.0126
- rand r2: CAST − Cal-tree: -0.042 [-0.053, -0.031] n=40 W/T/L 35/3/2 p_holm=0.0126
- rand r2: CAST-SP − CAST-Cal: +0.003 [-0.007, +0.013] n=40 W/T/L 15/9/16 p_holm=1.0000
- rand r4: CAST − ASTRAL-III: -0.013 [-0.019, -0.007] n=40 W/T/L 23/13/4 p_holm=0.0162
- rand r4: CAST − ASTRAL-IV: -0.018 [-0.024, -0.012] n=40 W/T/L 31/3/6 p_holm=0.0126
- rand r4: CAST − Asteroid (random starts): -0.017 [-0.025, -0.010] n=40 W/T/L 26/8/6 p_holm=0.0126
- rand r4: CAST − Asteroid (own start): -0.080 [-0.093, -0.068] n=40 W/T/L 39/0/1 p_holm=0.0126
- rand r4: CAST − ASTRID-2: -0.014 [-0.022, -0.007] n=40 W/T/L 25/4/11 p_holm=0.0300
- rand r4: CAST − NJ*: +0.001 [-0.005, +0.006] n=34 W/T/L 10/9/15 p_holm=1.0000
- rand r4: CAST − BioNJ*: +0.000 [-0.004, +0.004] n=40 W/T/L 13/10/17 p_holm=1.0000
- rand r4: CAST − MVR*: -0.001 [-0.006, +0.004] n=39 W/T/L 14/10/15 p_holm=1.0000
- rand r4: CAST − AE: -0.007 [-0.013, -0.002] n=40 W/T/L 23/10/7 p_holm=0.8784
- rand r4: CAST − MF: -0.032 [-0.044, -0.021] n=40 W/T/L 31/2/7 p_holm=0.0126
- rand r4: CAST − triangle fill: -0.018 [-0.026, -0.012] n=40 W/T/L 28/8/4 p_holm=0.0126
- rand r4: CAST − SP-tree: -0.016 [-0.024, -0.009] n=40 W/T/L 25/11/4 p_holm=0.0126
- rand r4: CAST − Cal-tree: -0.008 [-0.014, -0.003] n=40 W/T/L 20/14/6 p_holm=0.1600
- rand r4: CAST-SP − CAST-Cal: -0.002 [-0.008, +0.004] n=40 W/T/L 13/13/14 p_holm=1.0000
- rand r8: CAST − ASTRAL-III: -0.004 [-0.008, -0.000] n=40 W/T/L 18/16/6 p_holm=1.0000
- rand r8: CAST − ASTRAL-IV: -0.018 [-0.023, -0.013] n=40 W/T/L 32/4/4 p_holm=0.0126
- rand r8: CAST − Asteroid (random starts): -0.021 [-0.026, -0.015] n=40 W/T/L 33/1/6 p_holm=0.0126
- rand r8: CAST − Asteroid (own start): -0.046 [-0.052, -0.040] n=40 W/T/L 40/0/0 p_holm=0.0126
- rand r8: CAST − ASTRID-2: -0.009 [-0.014, -0.004] n=40 W/T/L 26/6/8 p_holm=0.0798
- rand r8: CAST − NJ*: -0.002 [-0.007, +0.004] n=35 W/T/L 13/13/9 p_holm=1.0000
- rand r8: CAST − BioNJ*: -0.001 [-0.006, +0.004] n=36 W/T/L 16/9/11 p_holm=1.0000
- rand r8: CAST − MVR*: -0.001 [-0.006, +0.006] n=33 W/T/L 10/14/9 p_holm=1.0000
- rand r8: CAST − AE: +0.003 [-0.002, +0.007] n=40 W/T/L 9/15/16 p_holm=1.0000
- rand r8: CAST − MF: -0.014 [-0.020, -0.008] n=40 W/T/L 28/8/4 p_holm=0.0162
- rand r8: CAST − triangle fill: -0.013 [-0.017, -0.009] n=40 W/T/L 30/8/2 p_holm=0.0126
- rand r8: CAST − SP-tree: -0.012 [-0.016, -0.008] n=40 W/T/L 25/15/0 p_holm=0.0126
- rand r8: CAST − Cal-tree: +0.001 [-0.002, +0.004] n=40 W/T/L 8/26/6 p_holm=1.0000
- rand r8: CAST-SP − CAST-Cal: +0.006 [+0.002, +0.011] n=40 W/T/L 8/15/17 p_holm=0.5363
- frag f25: CAST − ASTRAL-III: -0.018 [-0.034, -0.001] n=40 W/T/L 22/5/13 p_holm=1.0000
- frag f25: CAST − ASTRAL-IV: -0.052 [-0.075, -0.030] n=40 W/T/L 26/5/9 p_holm=0.0162
- frag f25: CAST − Asteroid (random starts): +0.003 [-0.001, +0.007] n=40 W/T/L 10/15/15 p_holm=1.0000
- frag f25: CAST − Asteroid (own start): -0.003 [-0.006, +0.001] n=40 W/T/L 19/12/9 p_holm=1.0000
- frag f25: CAST − ASTRID-2: -0.056 [-0.073, -0.039] n=40 W/T/L 31/6/3 p_holm=0.0126
- frag f25: CAST − NJ*: -0.055 [-0.072, -0.038] n=40 W/T/L 33/5/2 p_holm=0.0126
- frag f25: CAST − BioNJ*: -0.036 [-0.053, -0.021] n=40 W/T/L 28/5/7 p_holm=0.0126
- frag f25: CAST − MVR*: -0.015 [-0.028, -0.002] n=40 W/T/L 19/9/12 p_holm=1.0000
- frag f25: CAST − AE: -0.083 [-0.098, -0.068] n=40 W/T/L 39/1/0 p_holm=0.0126
- frag f25: CAST − MF: -0.059 [-0.074, -0.044] n=40 W/T/L 37/1/2 p_holm=0.0126
- frag f25: CAST − triangle fill: -0.062 [-0.079, -0.045] n=40 W/T/L 37/1/2 p_holm=0.0126
- frag f25: CAST − SP-tree: -0.063 [-0.079, -0.047] n=40 W/T/L 37/1/2 p_holm=0.0126
- frag f25: CAST − Cal-tree: -0.065 [-0.082, -0.049] n=40 W/T/L 36/3/1 p_holm=0.0126
- frag f25: CAST-SP − CAST-Cal: +0.001 [-0.002, +0.003] n=40 W/T/L 7/26/7 p_holm=1.0000
- frag f50: CAST − ASTRAL-III: -0.053 [-0.071, -0.035] n=40 W/T/L 34/3/3 p_holm=0.0126
- frag f50: CAST − ASTRAL-IV: -0.117 [-0.150, -0.087] n=40 W/T/L 33/3/4 p_holm=0.0126
- frag f50: CAST − Asteroid (random starts): -0.012 [-0.019, -0.006] n=40 W/T/L 24/8/8 p_holm=0.0540
- frag f50: CAST − Asteroid (own start): -0.011 [-0.019, -0.003] n=40 W/T/L 25/6/9 p_holm=0.2660
- frag f50: CAST − ASTRID-2: -0.093 [-0.114, -0.075] n=40 W/T/L 40/0/0 p_holm=0.0126
- frag f50: CAST − NJ*: -0.054 [-0.074, -0.035] n=40 W/T/L 32/4/4 p_holm=0.0126
- frag f50: CAST − BioNJ*: -0.044 [-0.062, -0.026] n=40 W/T/L 29/4/7 p_holm=0.0126
- frag f50: CAST − MVR*: -0.031 [-0.047, -0.014] n=40 W/T/L 25/7/8 p_holm=0.0300
- frag f50: CAST − AE: -0.148 [-0.167, -0.128] n=40 W/T/L 40/0/0 p_holm=0.0126
- frag f50: CAST − MF: -0.099 [-0.119, -0.079] n=40 W/T/L 38/0/2 p_holm=0.0126
- frag f50: CAST − triangle fill: -0.099 [-0.119, -0.080] n=40 W/T/L 38/1/1 p_holm=0.0126
- frag f50: CAST − SP-tree: -0.102 [-0.121, -0.083] n=40 W/T/L 39/0/1 p_holm=0.0126
- frag f50: CAST − Cal-tree: -0.104 [-0.122, -0.086] n=40 W/T/L 40/0/0 p_holm=0.0126
- frag f50: CAST-SP − CAST-Cal: +0.000 [-0.005, +0.005] n=40 W/T/L 13/16/11 p_holm=1.0000
- frag f75: CAST − ASTRAL-III: -0.057 [-0.074, -0.041] n=40 W/T/L 35/0/5 p_holm=0.0126
- frag f75: CAST − ASTRAL-IV: -0.157 [-0.182, -0.134] n=40 W/T/L 40/0/0 p_holm=0.0126
- frag f75: CAST − Asteroid (random starts): -0.016 [-0.025, -0.005] n=40 W/T/L 23/5/12 p_holm=0.2067
- frag f75: CAST − Asteroid (own start): -0.019 [-0.030, -0.009] n=40 W/T/L 29/4/7 p_holm=0.0300
- frag f75: CAST − ASTRID-2: -0.075 [-0.099, -0.053] n=40 W/T/L 35/1/4 p_holm=0.0126
- frag f75: CAST − NJ*: -0.022 [-0.036, -0.006] n=40 W/T/L 28/4/8 p_holm=0.2997
- frag f75: CAST − BioNJ*: -0.016 [-0.030, -0.001] n=40 W/T/L 26/2/12 p_holm=1.0000
- frag f75: CAST − MVR*: -0.010 [-0.023, +0.005] n=40 W/T/L 24/4/12 p_holm=1.0000
- frag f75: CAST − AE: -0.113 [-0.139, -0.086] n=40 W/T/L 38/0/2 p_holm=0.0126
- frag f75: CAST − MF: -0.079 [-0.101, -0.054] n=40 W/T/L 33/0/7 p_holm=0.0126
- frag f75: CAST − triangle fill: -0.081 [-0.100, -0.063] n=40 W/T/L 38/1/1 p_holm=0.0126
- frag f75: CAST − SP-tree: -0.080 [-0.100, -0.062] n=40 W/T/L 37/1/2 p_holm=0.0126
- frag f75: CAST − Cal-tree: -0.077 [-0.099, -0.055] n=40 W/T/L 34/4/2 p_holm=0.0126
- frag f75: CAST-SP − CAST-Cal: +0.002 [-0.006, +0.010] n=40 W/T/L 15/7/18 p_holm=1.0000
- clade B: CAST − ASTRAL-III: -0.037 [-0.049, -0.026] n=120 W/T/L 83/6/31 p_holm=0.0126
- clade B: CAST − ASTRAL-IV: -0.190 [-0.205, -0.176] n=120 W/T/L 120/0/0 p_holm=0.0126
- clade B: CAST − Asteroid (random starts): -0.217 [-0.240, -0.195] n=120 W/T/L 118/1/1 p_holm=0.0126
- clade B: CAST − Asteroid (own start): -0.484 [-0.518, -0.450] n=120 W/T/L 120/0/0 p_holm=0.0126
- clade B: CAST − ASTRID-2: +0.013 [+0.002, +0.024] n=120 W/T/L 44/11/65 p_holm=1.0000
- clade B: CAST − NJ*: -0.026 [-0.040, -0.011] n=99 W/T/L 69/2/28 p_holm=0.0616
- clade B: CAST − BioNJ*: -0.025 [-0.040, -0.010] n=98 W/T/L 65/7/26 p_holm=0.0506
- clade B: CAST − MVR*: -0.004 [-0.020, +0.012] n=85 W/T/L 47/5/33 p_holm=1.0000
- clade B: CAST − AE: -0.018 [-0.036, +0.000] n=120 W/T/L 64/7/49 p_holm=1.0000
- clade B: CAST − MF: -0.259 [-0.277, -0.240] n=120 W/T/L 117/1/2 p_holm=0.0126
- clade B: CAST − triangle fill: -0.029 [-0.044, -0.013] n=120 W/T/L 75/4/41 p_holm=0.0204
- clade B: CAST − SP-tree: +0.031 [+0.019, +0.045] n=120 W/T/L 46/8/66 p_holm=0.0126
- clade B: CAST − Cal-tree: +0.002 [-0.012, +0.017] n=120 W/T/L 60/2/58 p_holm=1.0000
- clade B: CAST-SP − CAST-Cal: -0.010 [-0.017, -0.004] n=120 W/T/L 63/19/38 p_holm=0.0376
- clade OB: CAST − ASTRAL-III: -0.123 [-0.137, -0.109] n=120 W/T/L 114/1/5 p_holm=0.0126
- clade OB: CAST − ASTRAL-IV: -0.140 [-0.160, -0.120] n=119 W/T/L 105/7/7 p_holm=0.0126
- clade OB: CAST − Asteroid (random starts): -0.115 [-0.137, -0.092] n=120 W/T/L 90/9/21 p_holm=0.0126
- clade OB: CAST − Asteroid (own start): -0.383 [-0.418, -0.348] n=120 W/T/L 118/0/2 p_holm=0.0126
- clade OB: CAST − ASTRID-2: -0.127 [-0.141, -0.113] n=120 W/T/L 113/1/6 p_holm=0.0126
- clade OB: CAST − NJ*: -0.173 [-0.189, -0.159] n=116 W/T/L 114/0/2 p_holm=0.0126
- clade OB: CAST − BioNJ*: -0.178 [-0.193, -0.164] n=116 W/T/L 115/0/1 p_holm=0.0126
- clade OB: CAST − MVR*: -0.173 [-0.189, -0.158] n=111 W/T/L 110/0/1 p_holm=0.0126
- clade OB: CAST − AE: -0.084 [-0.099, -0.068] n=120 W/T/L 99/4/17 p_holm=0.0126
- clade OB: CAST − MF: -0.231 [-0.252, -0.210] n=120 W/T/L 117/2/1 p_holm=0.0126
- clade OB: CAST − triangle fill: -0.090 [-0.102, -0.078] n=120 W/T/L 110/1/9 p_holm=0.0126
- clade OB: CAST − SP-tree: -0.089 [-0.101, -0.077] n=120 W/T/L 108/3/9 p_holm=0.0126
- clade OB: CAST − Cal-tree: -0.110 [-0.124, -0.095] n=120 W/T/L 111/3/6 p_holm=0.0126
- clade OB: CAST-SP − CAST-Cal: -0.017 [-0.027, -0.006] n=120 W/T/L 63/20/37 p_holm=0.0984
- clade O: CAST − ASTRAL-III: -0.126 [-0.150, -0.102] n=40 W/T/L 39/0/1 p_holm=0.0126
- clade O: CAST − ASTRAL-IV: -0.079 [-0.108, -0.048] n=40 W/T/L 32/1/7 p_holm=0.0126
- clade O: CAST − Asteroid (random starts): -0.018 [-0.038, +0.001] n=40 W/T/L 21/6/13 p_holm=1.0000
- clade O: CAST − Asteroid (own start): -0.317 [-0.378, -0.253] n=40 W/T/L 40/0/0 p_holm=0.0126
- clade O: CAST − ASTRID-2: -0.108 [-0.135, -0.086] n=40 W/T/L 37/1/2 p_holm=0.0126
- clade O: CAST − NJ*: -0.141 [-0.166, -0.114] n=40 W/T/L 40/0/0 p_holm=0.0126
- clade O: CAST − BioNJ*: -0.152 [-0.175, -0.127] n=40 W/T/L 40/0/0 p_holm=0.0126
- clade O: CAST − MVR*: -0.141 [-0.163, -0.116] n=40 W/T/L 39/1/0 p_holm=0.0126
- clade O: CAST − AE: +0.005 [-0.020, +0.032] n=40 W/T/L 20/2/18 p_holm=1.0000
- clade O: CAST − MF: -0.096 [-0.117, -0.075] n=40 W/T/L 36/0/4 p_holm=0.0126
- clade O: CAST − triangle fill: -0.041 [-0.059, -0.022] n=40 W/T/L 29/4/7 p_holm=0.0126
- clade O: CAST − SP-tree: -0.048 [-0.069, -0.027] n=40 W/T/L 29/4/7 p_holm=0.0126
- clade O: CAST − Cal-tree: -0.019 [-0.041, +0.004] n=40 W/T/L 26/3/11 p_holm=1.0000
- clade O: CAST-SP − CAST-Cal: +0.020 [-0.003, +0.042] n=40 W/T/L 12/9/19 p_holm=1.0000

## Family 4: ASTRAL-II

- high: CAST − ASTRAL-III: +0.005 [-0.011, +0.023] n=30 W/T/L 15/1/14 p_holm=1.0000
- high: CAST − ASTRAL-IV: -0.123 [-0.154, -0.093] n=30 W/T/L 29/0/1 p_holm=0.0018
- high: CAST − SP-tree: -0.104 [-0.122, -0.086] n=30 W/T/L 29/1/0 p_holm=0.0018
- high: CAST − Cal-tree: -0.085 [-0.103, -0.068] n=30 W/T/L 30/0/0 p_holm=0.0018
- high: CAST-SP − CAST-Cal: -0.007 [-0.029, +0.015] n=30 W/T/L 16/3/11 p_holm=1.0000
- high: CAST − CAST-SP: -0.013 [-0.029, +0.001] n=30 W/T/L 11/13/6 p_holm=0.7847
- low: CAST − ASTRAL-III: -0.012 [-0.029, +0.005] n=30 W/T/L 17/1/12 p_holm=1.0000
- low: CAST − ASTRAL-IV: -0.120 [-0.150, -0.091] n=30 W/T/L 26/1/3 p_holm=0.0018
- low: CAST − SP-tree: -0.083 [-0.102, -0.065] n=30 W/T/L 29/1/0 p_holm=0.0018
- low: CAST − Cal-tree: -0.070 [-0.089, -0.052] n=30 W/T/L 29/0/1 p_holm=0.0018
- low: CAST-SP − CAST-Cal: +0.002 [-0.011, +0.014] n=30 W/T/L 11/4/15 p_holm=1.0000
- low: CAST − CAST-SP: -0.008 [-0.017, +0.001] n=30 W/T/L 11/14/5 p_holm=0.7847
- both: CAST − ASTRAL-III: -0.003 [-0.015, +0.009] n=60 W/T/L 32/2/26 p_holm=1.0000
- both: CAST − ASTRAL-IV: -0.121 [-0.143, -0.099] n=60 W/T/L 55/1/4 p_holm=0.0018
- both: CAST − SP-tree: -0.093 [-0.106, -0.081] n=60 W/T/L 58/2/0 p_holm=0.0018
- both: CAST − Cal-tree: -0.078 [-0.091, -0.064] n=60 W/T/L 59/0/1 p_holm=0.0018
- both: CAST-SP − CAST-Cal: -0.003 [-0.015, +0.010] n=60 W/T/L 27/7/26 p_holm=1.0000
- both: CAST − CAST-SP: -0.011 [-0.020, -0.002] n=60 W/T/L 22/27/11 p_holm=0.1782
