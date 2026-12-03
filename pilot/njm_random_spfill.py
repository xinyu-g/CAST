"""Shortest-path fill (mas.spfill) on the random-studies datasets of njm_random_studies.py (2026-11-08).

Adds two methods to each data/full/njm_rand/<run>: spfill (shortest-path fill + FastME) and cast_sp (Asteroid -t
from the spfill tree), scored like njm_random_studies.py. Answers whether spfill, like the triangle fill, loses to
the calibrated fill when studies are not clades.

  python njm_random_spfill.py [workers]   ->  spfill.json per run dir, results/full/njm_random_spfill.json
"""
import json, os, subprocess, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import metrics, mas, tree_free as tf

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = f"{HERE}/data/full/njm_rand"


def run_one(d):
    path = f"{d}/spfill.json"
    if os.path.exists(path):
        return json.load(open(path))
    taxa = tf.read_taxa(d)
    D = tf.read_csv(f"{d}/m.D.csv")
    sfile = f"{d}/species.tre"
    st, info = mas.spfill(D, taxa, f"{d}/m.spfill")
    out = {"run": os.path.basename(d), "info": info, "score": {}}
    trees = {"spfill": st}
    if metrics.ok(st):
        subprocess.run([mas.ASTEROID, "-i", f"{d}/genes.tre", "-p", f"{d}/m.cast_sp", "-t", st], capture_output=True)
        trees["cast_sp"] = f"{d}/m.cast_sp.bestTree.newick"
    for m, f in trees.items():
        s = metrics.score(f, sfile, taxa)
        out["score"][m] = s if s == "FAIL" else s | metrics.fn_fp(f, sfile, taxa)
    json.dump(out, open(path, "w"), indent=1)
    print(json.dumps({"run": out["run"], "nRF": {m: (v if v == "FAIL" else v["nRF"]) for m, v in out["score"].items()}}), flush=True)
    return out


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    dirs = sorted(f"{BASE}/{x}" for x in os.listdir(BASE))
    with Pool(workers) as pool:
        rows = pool.map(run_one, dirs)
    json.dump(rows, open(f"{HERE}/results/full/njm_random_spfill.json", "w"), indent=1)


if __name__ == "__main__":
    main()
