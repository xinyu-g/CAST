# Tie rule for two-start CAST (tie_rule.py)

Exact L from prec.rescore.py, nRF from tri3.json (no search rerun). tie_cal = ties to Cal (current CAST); tie_sp = ties to SP; tie_qs = ties to the higher ASTRAL-III quartet score (astral 5.7.8 -q), then Cal. Paired nRF differences first − second (negative = first better), 95% bootstrap interval, sign-flip p; family A (tie_sp − tie_cal, tie_qs − tie_cal) and family B (rules vs CAST-SP / CAST-Cal) Holm-adjusted separately within each pattern.

## njm (120 runs)

| group | n | exact ties | choice changes (SP vs Cal rule) | of which nRF differs | SP better / Cal better on ties | QS also tied | CAST-SP | CAST-Cal | ties→Cal | ties→SP | ties→QS |
|---|---|---|---|---|---|---|---|---|---|---|---|
| all | 120 | 41 | 41 | 22 | 14 / 8 | 39 | 0.2135 | 0.2366 | 0.2093 | 0.2065 | 0.2093 |
| est_c2 | 20 | 8 | 8 | 2 | 0 / 2 | 8 | 0.2041 | 0.1791 | 0.1714 | 0.1775 | 0.1714 |
| est_c4 | 20 | 4 | 4 | 2 | 1 / 1 | 3 | 0.2454 | 0.2755 | 0.2362 | 0.2367 | 0.2362 |
| est_c8 | 20 | 7 | 7 | 6 | 5 / 1 | 6 | 0.3005 | 0.3617 | 0.3250 | 0.3117 | 0.3250 |
| true_c2 | 20 | 13 | 13 | 3 | 1 / 2 | 13 | 0.1250 | 0.0975 | 0.0959 | 0.0990 | 0.0959 |
| true_c4 | 20 | 6 | 6 | 6 | 4 / 2 | 6 | 0.1663 | 0.2046 | 0.1760 | 0.1709 | 0.1760 |
| true_c8 | 20 | 3 | 3 | 3 | 3 / 0 | 3 | 0.2398 | 0.3015 | 0.2510 | 0.2428 | 0.2510 |

Family A (tie rules):

- all: tie_sp − tie_cal: -0.0028 [-0.0064, +0.0009] n=120 W/T/L 14/98/8 p=0.1612 p_holm=1.0000
- all: tie_qs − tie_cal: +0.0000 [+0.0000, +0.0000] n=120 W/T/L 0/120/0 p=1.0000 p_holm=1.0000
- est_c2: tie_sp − tie_cal: +0.0061 [+0.0000, +0.0168] n=20 W/T/L 0/18/2 p=0.4980 p_holm=1.0000
- est_c2: tie_qs − tie_cal: +0.0000 [+0.0000, +0.0000] n=20 W/T/L 0/20/0 p=1.0000 p_holm=1.0000
- est_c4: tie_sp − tie_cal: +0.0005 [-0.0031, +0.0046] n=20 W/T/L 1/18/1 p=1.0000 p_holm=1.0000
- est_c4: tie_qs − tie_cal: +0.0000 [+0.0000, +0.0000] n=20 W/T/L 0/20/0 p=1.0000 p_holm=1.0000
- est_c8: tie_sp − tie_cal: -0.0133 [-0.0265, -0.0020] n=20 W/T/L 5/14/1 p=0.0603 p_holm=0.8441
- est_c8: tie_qs − tie_cal: +0.0000 [+0.0000, +0.0000] n=20 W/T/L 0/20/0 p=1.0000 p_holm=1.0000
- true_c2: tie_sp − tie_cal: +0.0031 [-0.0010, +0.0087] n=20 W/T/L 1/17/2 p=0.5032 p_holm=1.0000
- true_c2: tie_qs − tie_cal: +0.0000 [+0.0000, +0.0000] n=20 W/T/L 0/20/0 p=1.0000 p_holm=1.0000
- true_c4: tie_sp − tie_cal: -0.0051 [-0.0133, +0.0020] n=20 W/T/L 4/14/2 p=0.2792 p_holm=1.0000
- true_c4: tie_qs − tie_cal: +0.0000 [+0.0000, +0.0000] n=20 W/T/L 0/20/0 p=1.0000 p_holm=1.0000
- true_c8: tie_sp − tie_cal: -0.0082 [-0.0209, +0.0000] n=20 W/T/L 3/17/0 p=0.2522 p_holm=1.0000
- true_c8: tie_qs − tie_cal: +0.0000 [+0.0000, +0.0000] n=20 W/T/L 0/20/0 p=1.0000 p_holm=1.0000

Family B (rules vs single starts):

- all: tie_cal − cast_sp: -0.0043 [-0.0122, +0.0031] n=120 W/T/L 27/67/26 p=0.2852 p_holm=1.0000
- all: tie_cal − cast_cal: -0.0274 [-0.0351, -0.0196] n=120 W/T/L 44/74/2 p=0.0001 p_holm=0.0028
- all: tie_sp − cast_sp: -0.0071 [-0.0138, -0.0005] n=120 W/T/L 19/89/12 p=0.0436 p_holm=0.5667
- all: tie_sp − cast_cal: -0.0302 [-0.0382, -0.0214] n=120 W/T/L 58/52/10 p=0.0001 p_holm=0.0028
- est_c2: tie_cal − cast_sp: -0.0327 [-0.0572, -0.0117] n=20 W/T/L 8/11/1 p=0.0076 p_holm=0.1368
- est_c2: tie_cal − cast_cal: -0.0077 [-0.0169, -0.0005] n=20 W/T/L 4/15/1 p=0.1285 p_holm=1.0000
- est_c2: tie_sp − cast_sp: -0.0265 [-0.0505, -0.0066] n=20 W/T/L 6/13/1 p=0.0336 p_holm=0.4703
- est_c2: tie_sp − cast_cal: -0.0015 [-0.0138, +0.0117] n=20 W/T/L 4/13/3 p=0.8762 p_holm=1.0000
- est_c4: tie_cal − cast_sp: -0.0092 [-0.0199, -0.0005] n=20 W/T/L 4/15/1 p=0.1247 p_holm=1.0000
- est_c4: tie_cal − cast_cal: -0.0393 [-0.0587, -0.0214] n=20 W/T/L 12/8/0 p=0.0003 p_holm=0.0075
- est_c4: tie_sp − cast_sp: -0.0087 [-0.0184, +0.0000] n=20 W/T/L 3/17/0 p=0.2471 p_holm=1.0000
- est_c4: tie_sp − cast_cal: -0.0388 [-0.0587, -0.0204] n=20 W/T/L 13/6/1 p=0.0007 p_holm=0.0161
- est_c8: tie_cal − cast_sp: +0.0245 [+0.0102, +0.0398] n=20 W/T/L 1/11/8 p=0.0063 p_holm=0.1197
- est_c8: tie_cal − cast_cal: -0.0367 [-0.0577, -0.0173] n=20 W/T/L 9/11/0 p=0.0039 p_holm=0.0780
- est_c8: tie_sp − cast_sp: +0.0112 [+0.0000, +0.0245] n=20 W/T/L 0/17/3 p=0.2437 p_holm=1.0000
- est_c8: tie_sp − cast_cal: -0.0500 [-0.0694, -0.0311] n=20 W/T/L 14/5/1 p=0.0001 p_holm=0.0028
- true_c2: tie_cal − cast_sp: -0.0291 [-0.0515, -0.0112] n=20 W/T/L 8/11/1 p=0.0085 p_holm=0.1445
- true_c2: tie_cal − cast_cal: -0.0015 [-0.0046, +0.0000] n=20 W/T/L 1/19/0 p=1.0000 p_holm=1.0000
- true_c2: tie_sp − cast_sp: -0.0260 [-0.0480, -0.0076] n=20 W/T/L 6/14/0 p=0.0309 p_holm=0.4634
- true_c2: tie_sp − cast_cal: +0.0015 [-0.0041, +0.0077] n=20 W/T/L 2/16/2 p=0.8781 p_holm=1.0000
- true_c4: tie_cal − cast_sp: +0.0097 [-0.0056, +0.0250] n=20 W/T/L 4/8/8 p=0.2762 p_holm=1.0000
- true_c4: tie_cal − cast_cal: -0.0286 [-0.0485, -0.0102] n=20 W/T/L 7/12/1 p=0.0169 p_holm=0.2704
- true_c4: tie_sp − cast_sp: +0.0046 [-0.0077, +0.0184] n=20 W/T/L 2/14/4 p=0.5872 p_holm=1.0000
- true_c4: tie_sp − cast_cal: -0.0337 [-0.0536, -0.0148] n=20 W/T/L 11/6/3 p=0.0032 p_holm=0.0672
- true_c8: tie_cal − cast_sp: +0.0112 [+0.0005, +0.0250] n=20 W/T/L 2/11/7 p=0.1149 p_holm=1.0000
- true_c8: tie_cal − cast_cal: -0.0505 [-0.0755, -0.0270] n=20 W/T/L 11/9/0 p=0.0016 p_holm=0.0352
- true_c8: tie_sp − cast_sp: +0.0031 [-0.0036, +0.0102] n=20 W/T/L 2/14/4 p=0.5338 p_holm=1.0000
- true_c8: tie_sp − cast_cal: -0.0587 [-0.0832, -0.0367] n=20 W/T/L 14/6/0 p=0.0003 p_holm=0.0075

## frag (120 runs)

| group | n | exact ties | choice changes (SP vs Cal rule) | of which nRF differs | SP better / Cal better on ties | QS also tied | CAST-SP | CAST-Cal | ties→Cal | ties→SP | ties→QS |
|---|---|---|---|---|---|---|---|---|---|---|---|
| all | 120 | 90 | 90 | 50 | 28 / 22 | 76 | 0.4506 | 0.4498 | 0.4496 | 0.4491 | 0.4491 |
| f25 | 40 | 35 | 35 | 12 | 7 / 5 | 33 | 0.2367 | 0.2362 | 0.2365 | 0.2362 | 0.2362 |
| f50 | 40 | 34 | 34 | 21 | 12 / 9 | 28 | 0.4181 | 0.4186 | 0.4184 | 0.4184 | 0.4184 |
| f75 | 40 | 21 | 21 | 17 | 9 / 8 | 15 | 0.6969 | 0.6946 | 0.6939 | 0.6929 | 0.6929 |

Family A (tie rules):

- all: tie_sp − tie_cal: -0.0004 [-0.0027, +0.0020] n=120 W/T/L 28/70/22 p=0.7630 p_holm=1.0000
- all: tie_qs − tie_cal: -0.0004 [-0.0010, +0.0001] n=120 W/T/L 4/115/1 p=0.2522 p_holm=1.0000
- f25: tie_sp − tie_cal: -0.0003 [-0.0020, +0.0020] n=40 W/T/L 7/28/5 p=1.0000 p_holm=1.0000
- f25: tie_qs − tie_cal: -0.0003 [-0.0008, +0.0000] n=40 W/T/L 1/39/0 p=1.0000 p_holm=1.0000
- f50: tie_sp − tie_cal: +0.0000 [-0.0043, +0.0048] n=40 W/T/L 12/19/9 p=1.0000 p_holm=1.0000
- f50: tie_qs − tie_cal: +0.0000 [-0.0008, +0.0008] n=40 W/T/L 1/38/1 p=1.0000 p_holm=1.0000
- f75: tie_sp − tie_cal: -0.0010 [-0.0064, +0.0041] n=40 W/T/L 9/23/8 p=0.7805 p_holm=1.0000
- f75: tie_qs − tie_cal: -0.0010 [-0.0025, +0.0000] n=40 W/T/L 2/38/0 p=0.5032 p_holm=1.0000

Family B (rules vs single starts):

- all: tie_cal − cast_sp: -0.0010 [-0.0037, +0.0016] n=120 W/T/L 31/59/30 p=0.4388 p_holm=1.0000
- all: tie_cal − cast_cal: -0.0003 [-0.0020, +0.0014] n=120 W/T/L 6/110/4 p=0.7734 p_holm=1.0000
- all: tie_sp − cast_sp: -0.0014 [-0.0028, -0.0003] n=120 W/T/L 9/109/2 p=0.0309 p_holm=0.4944
- all: tie_sp − cast_cal: -0.0007 [-0.0036, +0.0023] n=120 W/T/L 34/60/26 p=0.6662 p_holm=1.0000
- f25: tie_cal − cast_sp: -0.0003 [-0.0026, +0.0018] n=40 W/T/L 6/27/7 p=0.8328 p_holm=1.0000
- f25: tie_cal − cast_cal: +0.0003 [+0.0000, +0.0008] n=40 W/T/L 0/39/1 p=1.0000 p_holm=1.0000
- f25: tie_sp − cast_sp: -0.0005 [-0.0015, +0.0000] n=40 W/T/L 1/39/0 p=1.0000 p_holm=1.0000
- f25: tie_sp − cast_cal: +0.0000 [-0.0020, +0.0023] n=40 W/T/L 7/27/6 p=1.0000 p_holm=1.0000
- f50: tie_cal − cast_sp: +0.0003 [-0.0046, +0.0048] n=40 W/T/L 10/17/13 p=0.9608 p_holm=1.0000
- f50: tie_cal − cast_cal: -0.0003 [-0.0008, +0.0000] n=40 W/T/L 1/39/0 p=1.0000 p_holm=1.0000
- f50: tie_sp − cast_sp: +0.0003 [-0.0008, +0.0015] n=40 W/T/L 1/38/1 p=1.0000 p_holm=1.0000
- f50: tie_sp − cast_cal: -0.0003 [-0.0046, +0.0043] n=40 W/T/L 13/18/9 p=0.9626 p_holm=1.0000
- f75: tie_cal − cast_sp: -0.0031 [-0.0092, +0.0033] n=40 W/T/L 15/15/10 p=0.3324 p_holm=1.0000
- f75: tie_cal − cast_cal: -0.0008 [-0.0054, +0.0043] n=40 W/T/L 5/32/3 p=0.7766 p_holm=1.0000
- f75: tie_sp − cast_sp: -0.0041 [-0.0077, -0.0010] n=40 W/T/L 7/32/1 p=0.0319 p_holm=0.4944
- f75: tie_sp − cast_cal: -0.0018 [-0.0092, +0.0054] n=40 W/T/L 14/15/11 p=0.6386 p_holm=1.0000

## clade (280 runs)

| group | n | exact ties | choice changes (SP vs Cal rule) | of which nRF differs | SP better / Cal better on ties | QS also tied | CAST-SP | CAST-Cal | ties→Cal | ties→SP | ties→QS |
|---|---|---|---|---|---|---|---|---|---|---|---|
| all | 280 | 93 | 93 | 60 | 35 / 25 | 77 | 0.3320 | 0.3408 | 0.3303 | 0.3282 | 0.3302 |
| B | 120 | 58 | 58 | 44 | 25 / 19 | 50 | 0.2877 | 0.2981 | 0.2938 | 0.2902 | 0.2937 |
| O | 40 | 10 | 10 | 3 | 2 / 1 | 5 | 0.3425 | 0.3224 | 0.3191 | 0.3178 | 0.3183 |
| OB | 120 | 25 | 25 | 13 | 8 / 5 | 22 | 0.3729 | 0.3897 | 0.3705 | 0.3697 | 0.3706 |

Family A (tie rules):

- all: tie_sp − tie_cal: -0.0021 [-0.0041, -0.0002] n=280 W/T/L 35/220/25 p=0.0326 p_holm=0.2608
- all: tie_qs − tie_cal: -0.0001 [-0.0004, +0.0001] n=280 W/T/L 2/276/2 p=0.4988 p_holm=1.0000
- B: tie_sp − tie_cal: -0.0037 [-0.0076, +0.0001] n=120 W/T/L 25/76/19 p=0.0687 p_holm=0.4808
- B: tie_qs − tie_cal: -0.0001 [-0.0005, +0.0003] n=120 W/T/L 1/118/1 p=1.0000 p_holm=1.0000
- O: tie_sp − tie_cal: -0.0013 [-0.0039, +0.0005] n=40 W/T/L 2/37/1 p=0.5008 p_holm=1.0000
- O: tie_qs − tie_cal: -0.0008 [-0.0023, +0.0000] n=40 W/T/L 1/39/0 p=1.0000 p_holm=1.0000
- OB: tie_sp − tie_cal: -0.0009 [-0.0032, +0.0011] n=120 W/T/L 8/107/5 p=0.4778 p_holm=1.0000
- OB: tie_qs − tie_cal: +0.0001 [+0.0000, +0.0003] n=120 W/T/L 0/119/1 p=1.0000 p_holm=1.0000

Family B (rules vs single starts):

- all: tie_cal − cast_sp: -0.0018 [-0.0061, +0.0022] n=280 W/T/L 63/153/64 p=0.3977 p_holm=1.0000
- all: tie_cal − cast_cal: -0.0105 [-0.0153, -0.0058] n=280 W/T/L 74/175/31 p=0.0001 p_holm=0.0016
- all: tie_sp − cast_sp: -0.0039 [-0.0077, -0.0005] n=280 W/T/L 38/213/29 p=0.0296 p_holm=0.2072
- all: tie_sp − cast_cal: -0.0127 [-0.0176, -0.0076] n=280 W/T/L 109/115/56 p=0.0001 p_holm=0.0016
- B: tie_cal − cast_sp: +0.0061 [+0.0018, +0.0104] n=120 W/T/L 23/61/36 p=0.0041 p_holm=0.0451
- B: tie_cal − cast_cal: -0.0043 [-0.0087, +0.0001] n=120 W/T/L 27/78/15 p=0.0595 p_holm=0.3570
- B: tie_sp − cast_sp: +0.0024 [+0.0007, +0.0044] n=120 W/T/L 4/105/11 p=0.0062 p_holm=0.0620
- B: tie_sp − cast_cal: -0.0080 [-0.0137, -0.0023] n=120 W/T/L 52/34/34 p=0.0071 p_holm=0.0639
- O: tie_cal − cast_sp: -0.0235 [-0.0417, -0.0077] n=40 W/T/L 15/19/6 p=0.0078 p_holm=0.0639
- O: tie_cal − cast_cal: -0.0034 [-0.0175, +0.0100] n=40 W/T/L 6/30/4 p=0.6542 p_holm=1.0000
- O: tie_sp − cast_sp: -0.0247 [-0.0425, -0.0098] n=40 W/T/L 14/22/4 p=0.0032 p_holm=0.0384
- O: tie_sp − cast_cal: -0.0046 [-0.0193, +0.0090] n=40 W/T/L 8/27/5 p=0.5206 p_holm=1.0000
- OB: tie_cal − cast_sp: -0.0023 [-0.0080, +0.0033] n=120 W/T/L 25/73/22 p=0.4360 p_holm=1.0000
- OB: tie_cal − cast_cal: -0.0192 [-0.0287, -0.0108] n=120 W/T/L 41/67/12 p=0.0001 p_holm=0.0016
- OB: tie_sp − cast_sp: -0.0032 [-0.0085, +0.0018] n=120 W/T/L 20/86/14 p=0.2507 p_holm=1.0000
- OB: tie_sp − cast_cal: -0.0200 [-0.0297, -0.0113] n=120 W/T/L 49/54/17 p=0.0002 p_holm=0.0026

