# Robustness of the case studies (case_robust.py)

Seeds: Asteroid -r 10 and CAST's Asteroid stage with seeds 1-5 (seed 1 = original run). Jackknife: one locus dropped, all methods rerun. W/T/L = replicates where CAST is better / tied / worse (families: more monophyletic; nRF: lower).

| dataset | seeds: CAST fam / nRF | seeds: Asteroid fam range / nRF range | seeds CAST vs Asteroid fam W/T/L | nRF W/T/L | jackknife n | jk CAST vs Asteroid fam W/T/L | nRF W/T/L | mean nRF diff | jk CAST vs ASTRAL fam W/T/L | nRF W/T/L | mean nRF diff | CAST pick SP/Cal |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| fish_Cichliformes_nuc | 1-1 / 0.748-0.748 | 1-1 / 0.739-0.768 | 0/5/0 | 4/0/1 | 13 | 0/13/0 | 11/0/2 | -0.0146 | 0/13/0 | 11/1/1 | -0.0045 | 9/4 |
| fish_Cyprinodontiformes_nuc | 9-9 / 0.366-0.366 | 9-9 / 0.366-0.394 | 0/5/0 | 4/1/0 | 11 | 3/8/0 | 8/1/2 | -0.0245 | 2/9/0 | 10/0/1 | -0.0174 | 1/10 |
| fish_Perciformes_nuc | 12-12 / 0.695-0.695 | 10-12 / 0.698-0.719 | 4/1/0 | 5/0/0 | 21 | 14/6/1 | 20/0/1 | -0.0179 | 8/6/7 | 13/2/6 | -0.0036 | 11/10 |
| fish_Pleuronectiformes_nuc | 3-3 / 0.624-0.624 | 2-3 / 0.615-0.633 | 4/1/0 | 2/1/2 | 12 | 9/2/1 | 9/0/3 | -0.0238 | 12/0/0 | 12/0/0 | -0.0719 | 2/10 |
| pyron_Iguania | 12-12 / 0.571-0.571 | 12-12 / 0.564-0.583 | 0/5/0 | 4/0/1 | 6 | 1/3/2 | 5/0/1 | -0.0103 | 4/1/1 | 5/0/1 | -0.0228 | 2/4 |
| pyron_Serpentes | 18-18 / 0.598-0.598 | 17-21 / 0.590-0.613 | 1/0/4 | 2/0/3 | 6 | 1/2/3 | 3/0/3 | -0.0028 | 4/2/0 | 5/0/1 | -0.0120 | 3/3 |
| pyron_Squamata | 47-47 / 0.556-0.556 | 43-48 / 0.558-0.568 | 4/0/1 | 5/0/0 | 7 | 4/2/1 | 7/0/0 | -0.0133 | 7/0/0 | 7/0/0 | -0.0384 | 5/2 |
