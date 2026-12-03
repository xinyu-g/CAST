"""One-round calibrated fill (2026-11-09): does ASTRID-Cal need its second round?

ASTRID-Cal (corrected.astrid_py) runs UPGMA*, then calibrated fill + FastME (NNI), then calibrated fill + FastME
(NNI + SPR). This variant runs UPGMA*, one calibrated fill, and one FastME with NNI + SPR, then Asteroid -t from it.
Compared with the two-round trees of njm_v2.py (v2.calfill.spr.tre, v2.cast) on the 120 incomplete NJMerge datasets.

  python cal_oneround.py [workers]   ->  results/full/cal_oneround.json
"""
import json, os, re, subprocess, sys
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import metrics, corrected as co, tree_free as tf

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = f"{HERE}/data/full/njm"
ASTEROID = f"{HERE}/bin/asteroid_v1.0_start"


def run_one(d):
    taxa = open(f"{d}/v2.D.csv").readline().strip().split(",")[1:]
    D = tf.read_csv(f"{d}/v2.D.csv")
    pre = f"{d}/v2.cal1"
    up = f"{pre}.upgma.tre"
    open(up, "w").write(co.upgma_star(D, taxa) + "\n")
    F = np.where(np.isnan(D), co.calibrated_fill(D, co.internode(up, taxa)), D)
    np.fill_diagonal(F, 0)
    t1 = tf.fastme(F, taxa, pre)  # NNI + SPR
    subprocess.run([ASTEROID, "-i", f"{d}/genes.tre", "-p", f"{pre}.cast", "-t", t1], capture_output=True)
    s = f"{d}/species.tre"
    row = {"run": os.path.basename(d),
           "one": metrics.score(t1, s, taxa)["nRF"], "two": metrics.score(f"{d}/v2.calfill.spr.tre", s, taxa)["nRF"],
           "cast_one": metrics.score(f"{pre}.cast.bestTree.newick", s, taxa)["nRF"],
           "cast_two": metrics.score(f"{d}/v2.cast.bestTree.newick", s, taxa)["nRF"]}
    print(json.dumps(row), flush=True)
    return row


if __name__ == "__main__":
    dirs = sorted(f"{BASE}/{x}" for x in os.listdir(BASE) if re.match(r"^(10M|500K)_\d+_(est|true)_(c2|c4|c8)$", x))
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as pool:
        rows = pool.map(run_one, dirs)
    json.dump(rows, open(f"{HERE}/results/full/cal_oneround.json", "w"), indent=1)
