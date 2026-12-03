# CAST-Tri and three-start CAST (tri_start.py)

All starts recomputed with cast.py's fills + FastME; Asteroid -t from each (macOS binary). Paired nRF differences (first − second; negative = first better), 95% bootstrap interval, sign-flip p, Holm within each pattern's family (cast_* tests only; trifill tests are descriptive).

Notes: stage-1 trees match the existing results in every run. For njm the existing CAST rows (njm_g200.json) were run on ada (Linux Asteroid build); macOS Asteroid from the same start differs in about half the runs (this laptop's own earlier CAST, cal1_all.json, matches 116/120). Asteroid's scores.txt has two decimals, so ties among starts are frequent and the tie rule (Cal, then SP, then Tri) decides many picks; see all3_tied / tied_top_diff_nRF.

## njm (120 runs)

Agreement with existing results (nRF): {"spfill": {"n": 120, "equal": 120, "mean_new": 0.3247, "mean_old": 0.3247, "mean_abs_diff": 0.0}, "calfill": {"n": 120, "equal": 120, "mean_new": 0.3301, "mean_old": 0.3301, "mean_abs_diff": 0.0}, "cast_sp": {"n": 120, "equal": 67, "mean_new": 0.2135, "mean_old": 0.216, "mean_abs_diff": 0.0123}, "cast_cal": {"n": 120, "equal": 54, "mean_new": 0.2366, "mean_old": 0.2372, "mean_abs_diff": 0.0151}, "cast": {"n": 120, "equal": 68, "mean_new": 0.2093, "mean_old": 0.2103, "mean_abs_diff": 0.0117}}

| group | trifill | spfill | calfill | cast_sp | cast_cal | cast_tri | cast | cast3 |
|---|---|---|---|---|---|---|---|---|
| all | 0.3305 | 0.3247 | 0.3301 | 0.2135 | 0.2366 | 0.2128 | 0.2093 | 0.2048 |
| c2 | 0.2355 | 0.2599 | 0.2171 | 0.1645 | 0.1383 | 0.1490 | 0.1337 | 0.1296 |
| c4 | 0.3299 | 0.3214 | 0.3380 | 0.2059 | 0.2401 | 0.2015 | 0.2061 | 0.1987 |
| c8 | 0.4263 | 0.3926 | 0.4352 | 0.2702 | 0.3316 | 0.2880 | 0.2880 | 0.2862 |

CAST3 picks (sp/cal/tri): {"all": {"sp": 40, "cal": 65, "tri": 15, "unique_best_sp": 18, "unique_best_cal": 16, "unique_best_tri": 15, "all3_tied": 35, "tied_top_diff_nRF": 45}, "c2": {"sp": 5, "cal": 31, "tri": 4, "unique_best_sp": 3, "unique_best_cal": 7, "unique_best_tri": 4, "all3_tied": 20, "tied_top_diff_nRF": 9}, "c4": {"sp": 19, "cal": 17, "tri": 4, "unique_best_sp": 7, "unique_best_cal": 3, "unique_best_tri": 4, "all3_tied": 8, "tied_top_diff_nRF": 17}, "c8": {"sp": 16, "cal": 17, "tri": 7, "unique_best_sp": 8, "unique_best_cal": 6, "unique_best_tri": 7, "all3_tied": 7, "tied_top_diff_nRF": 19}}

- all: cast_tri − cast_sp: -0.0007 [-0.0093, +0.0071] n=120 W/T/L 38/38/44 p=0.8737 p_holm=1.0000
- all: cast_tri − cast_cal: -0.0238 [-0.0344, -0.0123] n=120 W/T/L 63/24/33 p=0.0001 p_holm=0.0012
- all: cast3 − cast: -0.0044 [-0.0095, -0.0006] n=120 W/T/L 7/110/3 p=0.0510 p_holm=0.3570
- all: trifill − spfill: +0.0059 [-0.0048, +0.0156] n=120 W/T/L 35/19/66 p=0.2565 (not in Holm family)
- all: trifill − calfill: +0.0004 [-0.0111, +0.0134] n=120 W/T/L 57/10/53 p=0.9332 (not in Holm family)
- c2: cast_tri − cast_sp: -0.0156 [-0.0304, -0.0023] n=40 W/T/L 13/20/7 p=0.0349 p_holm=0.2792
- c2: cast_tri − cast_cal: +0.0107 [-0.0051, +0.0273] n=40 W/T/L 8/17/15 p=0.2139 p_holm=1.0000
- c2: cast3 − cast: -0.0041 [-0.0125, +0.0020] n=40 W/T/L 2/37/1 p=0.4894 p_holm=1.0000
- c2: trifill − spfill: -0.0245 [-0.0431, -0.0069] n=40 W/T/L 17/12/11 p=0.0127 (not in Holm family)
- c2: trifill − calfill: +0.0184 [-0.0072, +0.0441] n=40 W/T/L 15/1/24 p=0.1683 (not in Holm family)
- c4: cast_tri − cast_sp: -0.0043 [-0.0184, +0.0071] n=40 W/T/L 11/13/16 p=0.5480 p_holm=1.0000
- c4: cast_tri − cast_cal: -0.0385 [-0.0571, -0.0214] n=40 W/T/L 26/2/12 p=0.0002 p_holm=0.0022
- c4: cast3 − cast: -0.0074 [-0.0191, +0.0008] n=40 W/T/L 3/36/1 p=0.2390 p_holm=1.0000
- c4: trifill − spfill: +0.0084 [-0.0079, +0.0230] n=40 W/T/L 11/3/26 p=0.2796 (not in Holm family)
- c4: trifill − calfill: -0.0081 [-0.0257, +0.0094] n=40 W/T/L 19/5/16 p=0.3624 (not in Holm family)
- c8: cast_tri − cast_sp: +0.0179 [+0.0038, +0.0321] n=40 W/T/L 14/5/21 p=0.0160 p_holm=0.1440
- c8: cast_tri − cast_cal: -0.0436 [-0.0612, -0.0258] n=40 W/T/L 29/5/6 p=0.0002 p_holm=0.0022
- c8: cast3 − cast: -0.0018 [-0.0066, +0.0018] n=40 W/T/L 2/37/1 p=0.7523 p_holm=1.0000
- c8: trifill − spfill: +0.0337 [+0.0199, +0.0474] n=40 W/T/L 7/4/29 p=0.0001 (not in Holm family)
- c8: trifill − calfill: -0.0089 [-0.0265, +0.0082] n=40 W/T/L 23/4/13 p=0.3424 (not in Holm family)

## frag (120 runs)

Agreement with existing results (nRF): {"spfill": {"n": 120, "equal": 120, "mean_new": 0.531, "mean_old": 0.531, "mean_abs_diff": 0.0}, "calfill": {"n": 120, "equal": 120, "mean_new": 0.5314, "mean_old": 0.5314, "mean_abs_diff": 0.0}, "cast_sp": {"n": 120, "equal": 120, "mean_new": 0.4506, "mean_old": 0.4506, "mean_abs_diff": 0.0}, "cast_cal": {"n": 120, "equal": 119, "mean_new": 0.4498, "mean_old": 0.4497, "mean_abs_diff": 0.0002}, "cast": {"n": 120, "equal": 119, "mean_new": 0.4496, "mean_old": 0.4495, "mean_abs_diff": 0.0001}}

| group | trifill | spfill | calfill | cast_sp | cast_cal | cast_tri | cast | cast3 |
|---|---|---|---|---|---|---|---|---|
| all | 0.5302 | 0.5310 | 0.5314 | 0.4506 | 0.4498 | 0.4500 | 0.4496 | 0.4505 |
| f25 | 0.2990 | 0.2992 | 0.3013 | 0.2367 | 0.2362 | 0.2362 | 0.2365 | 0.2365 |
| f50 | 0.5171 | 0.5196 | 0.5222 | 0.4181 | 0.4186 | 0.4196 | 0.4184 | 0.4191 |
| f75 | 0.7745 | 0.7740 | 0.7707 | 0.6969 | 0.6946 | 0.6941 | 0.6939 | 0.6959 |

CAST3 picks (sp/cal/tri): {"all": {"sp": 13, "cal": 99, "tri": 8, "unique_best_sp": 6, "unique_best_cal": 4, "unique_best_tri": 8, "all3_tied": 89, "tied_top_diff_nRF": 62}, "f25": {"sp": 2, "cal": 37, "tri": 1, "unique_best_sp": 0, "unique_best_cal": 0, "unique_best_tri": 1, "all3_tied": 36, "tied_top_diff_nRF": 12}, "f50": {"sp": 3, "cal": 36, "tri": 1, "unique_best_sp": 1, "unique_best_cal": 1, "unique_best_tri": 1, "all3_tied": 33, "tied_top_diff_nRF": 28}, "f75": {"sp": 8, "cal": 26, "tri": 6, "unique_best_sp": 5, "unique_best_cal": 3, "unique_best_tri": 6, "all3_tied": 20, "tied_top_diff_nRF": 22}}

- all: cast_tri − cast_sp: -0.0006 [-0.0029, +0.0016] n=120 W/T/L 24/73/23 p=0.5901 p_holm=1.0000
- all: cast_tri − cast_cal: +0.0002 [-0.0026, +0.0030] n=120 W/T/L 39/47/34 p=0.9244 p_holm=1.0000
- all: cast3 − cast: +0.0009 [-0.0001, +0.0024] n=120 W/T/L 2/114/4 p=0.2241 p_holm=1.0000
- all: trifill − spfill: -0.0008 [-0.0034, +0.0018] n=120 W/T/L 29/69/22 p=0.6029 (not in Holm family)
- all: trifill − calfill: -0.0012 [-0.0085, +0.0059] n=120 W/T/L 53/13/54 p=0.7539 (not in Holm family)
- f25: cast_tri − cast_sp: -0.0005 [-0.0018, +0.0005] n=40 W/T/L 2/37/1 p=0.5024 p_holm=1.0000
- f25: cast_tri − cast_cal: -0.0000 [-0.0018, +0.0020] n=40 W/T/L 6/29/5 p=1.0000 p_holm=1.0000
- f25: cast3 − cast: +0.0000 [+0.0000, +0.0000] n=40 W/T/L 0/40/0 p=1.0000 p_holm=1.0000
- f25: trifill − spfill: -0.0003 [-0.0056, +0.0043] n=40 W/T/L 2/34/4 p=1.0000 (not in Holm family)
- f25: trifill − calfill: -0.0023 [-0.0112, +0.0061] n=40 W/T/L 18/6/16 p=0.6342 (not in Holm family)
- f50: cast_tri − cast_sp: +0.0015 [-0.0013, +0.0043] n=40 W/T/L 6/25/9 p=0.3694 p_holm=1.0000
- f50: cast_tri − cast_cal: +0.0010 [-0.0041, +0.0066] n=40 W/T/L 16/12/12 p=0.7395 p_holm=1.0000
- f50: cast3 − cast: +0.0008 [+0.0000, +0.0023] n=40 W/T/L 0/39/1 p=1.0000 p_holm=1.0000
- f50: trifill − spfill: -0.0025 [-0.0056, +0.0008] n=40 W/T/L 12/21/7 p=0.1665 (not in Holm family)
- f50: trifill − calfill: -0.0051 [-0.0191, +0.0094] n=40 W/T/L 22/1/17 p=0.4754 (not in Holm family)
- f75: cast_tri − cast_sp: -0.0028 [-0.0092, +0.0031] n=40 W/T/L 16/11/13 p=0.3765 p_holm=1.0000
- f75: cast_tri − cast_cal: -0.0005 [-0.0066, +0.0059] n=40 W/T/L 17/6/17 p=0.9130 p_holm=1.0000
- f75: cast3 − cast: +0.0020 [-0.0005, +0.0059] n=40 W/T/L 2/35/3 p=0.4439 p_holm=1.0000
- f75: trifill − spfill: +0.0005 [-0.0041, +0.0059] n=40 W/T/L 15/14/11 p=0.8557 (not in Holm family)
- f75: trifill − calfill: +0.0038 [-0.0117, +0.0186] n=40 W/T/L 13/6/21 p=0.6170 (not in Holm family)

## clade (280 runs)

Agreement with existing results (nRF): {"spfill": {"n": 280, "equal": 280, "mean_new": 0.362, "mean_old": 0.362, "mean_abs_diff": 0.0}, "calfill": {"n": 280, "equal": 280, "mean_new": 0.3791, "mean_old": 0.3791, "mean_abs_diff": 0.0}, "cast_sp": {"n": 280, "equal": 280, "mean_new": 0.332, "mean_old": 0.332, "mean_abs_diff": 0.0}, "cast_cal": {"n": 280, "equal": 280, "mean_new": 0.3408, "mean_old": 0.3408, "mean_abs_diff": 0.0}, "cast": {"n": 280, "equal": 280, "mean_new": 0.3303, "mean_old": 0.3303, "mean_abs_diff": 0.0}}

| group | trifill | spfill | calfill | cast_sp | cast_cal | cast_tri | cast | cast3 |
|---|---|---|---|---|---|---|---|---|
| all | 0.3871 | 0.3620 | 0.3791 | 0.3320 | 0.3408 | 0.3315 | 0.3303 | 0.3265 |
| B | 0.3231 | 0.2624 | 0.2918 | 0.2877 | 0.2981 | 0.2889 | 0.2938 | 0.2921 |
| O | 0.3595 | 0.3668 | 0.3379 | 0.3425 | 0.3224 | 0.3356 | 0.3191 | 0.3227 |
| OB | 0.4603 | 0.4600 | 0.4802 | 0.3729 | 0.3897 | 0.3728 | 0.3705 | 0.3621 |

CAST3 picks (sp/cal/tri): {"all": {"sp": 85, "cal": 140, "tri": 55, "unique_best_sp": 48, "unique_best_cal": 49, "unique_best_tri": 55, "all3_tied": 82, "tied_top_diff_nRF": 93}, "B": {"sp": 37, "cal": 70, "tri": 13, "unique_best_sp": 14, "unique_best_cal": 14, "unique_best_tri": 13, "all3_tied": 51, "tied_top_diff_nRF": 68}, "O": {"sp": 10, "cal": 22, "tri": 8, "unique_best_sp": 6, "unique_best_cal": 11, "unique_best_tri": 8, "all3_tied": 10, "tied_top_diff_nRF": 5}, "OB": {"sp": 38, "cal": 48, "tri": 34, "unique_best_sp": 28, "unique_best_cal": 24, "unique_best_tri": 34, "all3_tied": 21, "tied_top_diff_nRF": 20}}

- all: cast_tri − cast_sp: -0.0005 [-0.0050, +0.0042] n=280 W/T/L 109/67/104 p=0.8266 p_holm=1.0000
- all: cast_tri − cast_cal: -0.0093 [-0.0157, -0.0030] n=280 W/T/L 138/51/91 p=0.0038 p_holm=0.0380
- all: cast3 − cast: -0.0038 [-0.0068, -0.0010] n=280 W/T/L 38/229/13 p=0.0060 p_holm=0.0480
- all: trifill − spfill: +0.0251 [+0.0188, +0.0312] n=280 W/T/L 67/43/170 p=0.0001 (not in Holm family)
- all: trifill − calfill: +0.0080 [+0.0004, +0.0155] n=280 W/T/L 124/20/136 p=0.0400 (not in Holm family)
- B: cast_tri − cast_sp: +0.0011 [-0.0033, +0.0056] n=120 W/T/L 41/33/46 p=0.6484 p_holm=1.0000
- B: cast_tri − cast_cal: -0.0093 [-0.0148, -0.0037] n=120 W/T/L 62/22/36 p=0.0019 p_holm=0.0228
- B: cast3 − cast: -0.0017 [-0.0032, -0.0003] n=120 W/T/L 8/110/2 p=0.0272 p_holm=0.1904
- B: trifill − spfill: +0.0607 [+0.0529, +0.0682] n=120 W/T/L 5/7/108 p=0.0001 (not in Holm family)
- B: trifill − calfill: +0.0313 [+0.0216, +0.0417] n=120 W/T/L 29/9/82 p=0.0001 (not in Holm family)
- O: cast_tri − cast_sp: -0.0070 [-0.0242, +0.0072] n=40 W/T/L 16/11/13 p=0.4147 p_holm=1.0000
- O: cast_tri − cast_cal: +0.0131 [-0.0057, +0.0309] n=40 W/T/L 16/9/15 p=0.1890 p_holm=1.0000
- O: cast3 − cast: +0.0036 [-0.0049, +0.0142] n=40 W/T/L 5/32/3 p=0.5366 p_holm=1.0000
- O: trifill − spfill: -0.0072 [-0.0204, +0.0064] n=40 W/T/L 17/12/11 p=0.3402 (not in Holm family)
- O: trifill − calfill: +0.0217 [-0.0005, +0.0454] n=40 W/T/L 18/2/20 p=0.0866 (not in Holm family)
- OB: cast_tri − cast_sp: -0.0000 [-0.0079, +0.0081] n=120 W/T/L 52/23/45 p=0.9962 p_holm=1.0000
- OB: cast_tri − cast_cal: -0.0168 [-0.0286, -0.0051] n=120 W/T/L 60/20/40 p=0.0039 p_holm=0.0380
- OB: cast3 − cast: -0.0084 [-0.0141, -0.0030] n=120 W/T/L 25/87/8 p=0.0019 p_holm=0.0228
- OB: trifill − spfill: +0.0004 [-0.0066, +0.0075] n=120 W/T/L 45/24/51 p=0.9218 (not in Holm family)
- OB: trifill − calfill: -0.0199 [-0.0305, -0.0097] n=120 W/T/L 77/9/34 p=0.0003 (not in Holm family)

## rand (120 runs)

Agreement with existing results (nRF): {"spfill": {"n": 120, "equal": 120, "mean_new": 0.8254, "mean_old": 0.8254, "mean_abs_diff": 0.0}, "calfill": {"n": 120, "equal": 120, "mean_new": 0.8109, "mean_old": 0.8109, "mean_abs_diff": 0.0}, "cast_sp": {"n": 120, "equal": 114, "mean_new": 0.7966, "mean_old": 0.7969, "mean_abs_diff": 0.0008}, "cast_cal": {"n": 120, "equal": 117, "mean_new": 0.7944, "mean_old": 0.7943, "mean_abs_diff": 0.0003}, "cast": {"n": 120, "equal": 114, "mean_new": 0.7942, "mean_old": 0.7943, "mean_abs_diff": 0.0011}}

| group | trifill | spfill | calfill | cast_sp | cast_cal | cast_tri | cast | cast3 |
|---|---|---|---|---|---|---|---|---|
| all | 0.8265 | 0.8254 | 0.8109 | 0.7966 | 0.7944 | 0.8014 | 0.7942 | 0.7951 |
| r2 | 0.6362 | 0.6365 | 0.6130 | 0.5740 | 0.5712 | 0.5824 | 0.5696 | 0.5694 |
| r4 | 0.8957 | 0.8931 | 0.8855 | 0.8781 | 0.8799 | 0.8842 | 0.8776 | 0.8806 |
| r8 | 0.9477 | 0.9467 | 0.9342 | 0.9378 | 0.9322 | 0.9375 | 0.9355 | 0.9352 |

CAST3 picks (sp/cal/tri): {"all": {"sp": 35, "cal": 65, "tri": 20, "unique_best_sp": 24, "unique_best_cal": 23, "unique_best_tri": 20, "all3_tied": 28, "tied_top_diff_nRF": 44}, "r2": {"sp": 10, "cal": 25, "tri": 5, "unique_best_sp": 5, "unique_best_cal": 1, "unique_best_tri": 5, "all3_tied": 21, "tied_top_diff_nRF": 24}, "r4": {"sp": 10, "cal": 20, "tri": 10, "unique_best_sp": 6, "unique_best_cal": 10, "unique_best_tri": 10, "all3_tied": 4, "tied_top_diff_nRF": 10}, "r8": {"sp": 15, "cal": 20, "tri": 5, "unique_best_sp": 13, "unique_best_cal": 12, "unique_best_tri": 5, "all3_tied": 3, "tied_top_diff_nRF": 10}}

- all: cast_tri − cast_sp: +0.0048 [+0.0017, +0.0083] n=120 W/T/L 30/42/48 p=0.0030 p_holm=0.0300
- all: cast_tri − cast_cal: +0.0070 [+0.0034, +0.0105] n=120 W/T/L 23/37/60 p=0.0001 p_holm=0.0012
- all: cast3 − cast: +0.0009 [-0.0002, +0.0019] n=120 W/T/L 4/104/12 p=0.1304 p_holm=0.5215
- all: trifill − spfill: +0.0011 [-0.0013, +0.0036] n=120 W/T/L 26/56/38 p=0.3687 (not in Holm family)
- all: trifill − calfill: +0.0156 [+0.0119, +0.0194] n=120 W/T/L 11/28/81 p=0.0001 (not in Holm family)
- r2: cast_tri − cast_sp: +0.0084 [+0.0020, +0.0148] n=40 W/T/L 11/8/21 p=0.0158 p_holm=0.1192
- r2: cast_tri − cast_cal: +0.0112 [+0.0026, +0.0196] n=40 W/T/L 11/7/22 p=0.0149 p_holm=0.1192
- r2: cast3 − cast: -0.0003 [-0.0023, +0.0013] n=40 W/T/L 2/35/3 p=1.0000 p_holm=1.0000
- r2: trifill − spfill: -0.0003 [-0.0051, +0.0043] n=40 W/T/L 11/17/12 p=0.9187 (not in Holm family)
- r2: trifill − calfill: +0.0232 [+0.0143, +0.0327] n=40 W/T/L 6/7/27 p=0.0001 (not in Holm family)
- r4: cast_tri − cast_sp: +0.0061 [+0.0003, +0.0125] n=40 W/T/L 8/15/17 p=0.0510 p_holm=0.3060
- r4: cast_tri − cast_cal: +0.0043 [-0.0005, +0.0089] n=40 W/T/L 7/14/19 p=0.0785 p_holm=0.3925
- r4: cast3 − cast: +0.0031 [+0.0010, +0.0054] n=40 W/T/L 0/32/8 p=0.0063 p_holm=0.0567
- r4: trifill − spfill: +0.0026 [-0.0015, +0.0066] n=40 W/T/L 5/20/15 p=0.2461 (not in Holm family)
- r4: trifill − calfill: +0.0102 [+0.0064, +0.0140] n=40 W/T/L 2/14/24 p=0.0002 (not in Holm family)
- r8: cast_tri − cast_sp: -0.0003 [-0.0041, +0.0033] n=40 W/T/L 11/19/10 p=1.0000 p_holm=1.0000
- r8: cast_tri − cast_cal: +0.0054 [+0.0023, +0.0084] n=40 W/T/L 5/16/19 p=0.0015 p_holm=0.0165
- r8: cast3 − cast: -0.0003 [-0.0010, +0.0005] n=40 W/T/L 2/37/1 p=0.7424 p_holm=1.0000
- r8: trifill − spfill: +0.0010 [-0.0020, +0.0043] n=40 W/T/L 10/19/11 p=0.6384 (not in Holm family)
- r8: trifill − calfill: +0.0135 [+0.0094, +0.0176] n=40 W/T/L 3/7/30 p=0.0001 (not in Holm family)

