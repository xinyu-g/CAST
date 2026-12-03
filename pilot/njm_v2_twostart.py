"""Two-start CAST on all 200 NJMerge datasets of njm_v2.py (2026-11-08), to fill the cells of the proposal's
results table that njm_v2.py ran only with the calibrated start.

For each run dir: the shortest-path fill (mas.spfill) on the fixed matrix v2.D.csv -> v2.spfill.tre, Asteroid -t from
it -> v2.cast_sp.*, and CAST = v2.cast (calibrated start, from njm_v2.py) or v2.cast_sp, whichever has the better
Asteroid score (higher is better). Scores nRF, nQD, nFN, nFP for spfill, cast_sp and cast2 (the two-start CAST).

  python njm_v2_twostart.py [workers]   ->  v2ts.json per run dir, results/full/njm_v2_twostart.json
"""
import json, os, re, subprocess, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import metrics, mas, tree_free as tf

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = f"{HERE}/data/full/njm"
ASTEROID = f"{HERE}/bin/asteroid_v1.0_start"
score_of = lambda f: float(open(f).read().split()[0])


def run_one(d):
    path = f"{d}/v2ts.json"
    if os.path.exists(path):
        return json.load(open(path))
    taxa = open(f"{d}/v2.D.csv").readline().strip().split(",")[1:]
    D = tf.read_csv(f"{d}/v2.D.csv")
    sfile = f"{d}/species.tre"
    st, info = mas.spfill(D, taxa, f"{d}/v2.spfill")
    subprocess.run([ASTEROID, "-i", f"{d}/genes.tre", "-p", f"{d}/v2.cast_sp", "-t", st], capture_output=True)
    sc = {"cast": score_of(f"{d}/v2.cast.scores.txt"), "cast_sp": score_of(f"{d}/v2.cast_sp.scores.txt")}
    pick = max(sc, key=sc.get)
    trees = {"spfill": st, "cast_sp": f"{d}/v2.cast_sp.bestTree.newick",
             "cast2": f"{d}/v2.{pick}.bestTree.newick"}
    out = {"run": os.path.basename(d), "spfill_info": info, "asteroid_score": sc, "pick": pick, "score": {}}
    for m, f in trees.items():
        s = metrics.score(f, sfile, taxa)
        out["score"][m] = s if s == "FAIL" else s | metrics.fn_fp(f, sfile, taxa)
    json.dump(out, open(path, "w"), indent=1)
    print(json.dumps({"run": out["run"], "pick": pick,
                      "nRF": {m: (v if v == "FAIL" else v["nRF"]) for m, v in out["score"].items()}}), flush=True)
    return out


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    dirs = sorted(f"{BASE}/{x}" for x in os.listdir(BASE)
                  if re.match(r"^(10M|500K)_\d+_(est|true)_(full|u2|c2|c4|c8)$", x))
    print(len(dirs), "run dirs", flush=True)
    with Pool(workers) as pool:
        rows = pool.map(run_one, dirs)
    json.dump(rows, open(f"{HERE}/results/full/njm_v2_twostart.json", "w"), indent=1)


if __name__ == "__main__":
    main()
