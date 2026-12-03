"""Asteroid score check (2026-11-09): is Asteroid's error under study combination a search failure or an objective
failure? For each NJMerge dataset with c = 2, 4, 8 (fixed matrix, both gene-tree types): Asteroid's score of the true
species tree, the score and nRF after an Asteroid search started from the true tree, and the scores of Asteroid with
random starts (m.asteroid), Asteroid's own start (v2.ast_r0) and CAST (better of v2.cast, v2.cast_sp). Higher is better.

  python score_check.py [workers]   ->  results/full/score_check.json
"""
import json, os, re, subprocess, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import metrics

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = f"{HERE}/data/full/njm"
ASTEROID = f"{HERE}/bin/asteroid_v1.0_start"
score_of = lambda f: float(open(f).read().split()[0])


def run_one(d):
    out = f"{d}/sc.truestart"
    r = subprocess.run([ASTEROID, "-i", f"{d}/genes.tre", "-p", out, "-t", f"{d}/species.tre"], capture_output=True, text=True)
    start = float(re.search(r"Starting score: (\S+)", r.stdout).group(1))
    taxa = open(f"{d}/v2.D.csv").readline().strip().split(",")[1:]
    cast = max(score_of(f"{d}/v2.cast.scores.txt"), score_of(f"{d}/v2.cast_sp.scores.txt"))
    row = {"run": os.path.basename(d), "true": start, "true_searched": score_of(f"{out}.scores.txt"),
           "asteroid": score_of(f"{d}/m.asteroid.scores.txt"), "ast_r0": score_of(f"{d}/v2.ast_r0.scores.txt"),
           "cast": cast, "nrf_true_searched": metrics.score(f"{out}.bestTree.newick", f"{d}/species.tre", taxa)["nRF"]}
    print(json.dumps(row), flush=True)
    return row


if __name__ == "__main__":
    dirs = sorted(f"{BASE}/{x}" for x in os.listdir(BASE) if re.match(r"^(10M|500K)_\d+_(est|true)_(c2|c4|c8)$", x))
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as pool:
        rows = pool.map(run_one, dirs)
    json.dump(rows, open(f"{HERE}/results/full/score_check.json", "w"), indent=1)
