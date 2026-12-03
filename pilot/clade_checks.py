"""Checks on the clade-based deletion runs (2026-11-09), for every dataset of njm_clade.py.

1. ASTRAL quartet scores (ASTRAL-III -q, normalized) of the true species tree, ASTRAL-III's tree and CAST's tree.
   CAST above ASTRAL-III means ASTRAL-III's search missed a better tree under its own objective.
2. Asteroid scores (higher is better) of the true species tree, of the tree reached by an Asteroid search started
   from it, of the ASTRID-SP tree (start of CAST-SP) and of CAST's tree. The true tree scoring below CAST's tree
   means Asteroid's objective prefers a wrong tree.

  python clade_checks.py [workers]   ->  results/full/clade_checks.json
"""
import json, os, re, subprocess, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import metrics, pilot

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = f"{HERE}/data/full/njm_clade"
ASTEROID = f"{HERE}/bin/asteroid_v1.0_start"
score_of = lambda f: float(open(f).read().split()[0])


def qscore(tree, genes):
    out = subprocess.run(f"{pilot.ASTRAL3} -q {tree} -i {genes} 2>&1", shell=True, capture_output=True, text=True).stdout
    m = re.findall(r"Final normalized quartet score is:\s*([0-9.]+)", out)
    return float(m[-1]) if m else None


def asteroid_start(tree, genes, prefix):
    r = subprocess.run([ASTEROID, "-i", genes, "-p", prefix, "-t", tree], capture_output=True, text=True)
    return float(re.search(r"Starting score: (\S+)", r.stdout).group(1)), score_of(f"{prefix}.scores.txt")


def run_one(d):
    row = json.load(open(f"{d}/row.json"))
    g, s = f"{d}/genes.tre", f"{d}/species.tre"
    taxa = open(f"{d}/m.D.csv").readline().strip().split(",")[1:]
    out = {"run": os.path.basename(d), "variant": row["variant"], "level": row["level"], "gt": row["gt"],
           "nrf": {m: row["score"][m]["nRF"] for m in ("astral", "cast", "astrid_sp") if row["score"].get(m) not in (None, "FAIL")}}
    out["q"] = {"true": qscore(s, g), "astral": qscore(row["trees"]["astral"], g), "cast": qscore(row["trees"]["cast"], g)}
    true_start, true_searched = asteroid_start(s, g, f"{d}/ck.truestart")
    sp_start, _ = asteroid_start(row["trees"]["astrid_sp"], g, f"{d}/ck.spstart")
    out["a"] = {"true": true_start, "true_searched": true_searched, "astrid_sp": sp_start,
                "cast": row["asteroid_score"][row["cast_pick"]]}
    out["nrf"]["true_searched"] = metrics.score(f"{d}/ck.truestart.bestTree.newick", s, taxa)["nRF"]
    print(json.dumps(out), flush=True)
    return out


if __name__ == "__main__":
    dirs = sorted(f"{BASE}/{x}" for x in os.listdir(BASE) if os.path.exists(f"{BASE}/{x}/row.json"))
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as pool:
        rows = pool.map(run_one, dirs)
    json.dump(rows, open(f"{HERE}/results/full/clade_checks.json", "w"), indent=1)
