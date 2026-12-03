"""TREE-QMC (quartet MaxCut on gene-tree quartets) on the evaluation datasets.

Runs bin/tree-qmc-q (TREE-QMC commit 4582ea4) in its default gene-tree mode with artificial-taxon
normalization n2 (default) and n0 (none), and compares with the methods already in the grid JSONs.
"""
import glob, json, os, subprocess, sys, time
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid, test_bridge as tb

HERE = os.path.dirname(os.path.abspath(__file__))

def run_one(path):
    r = json.load(open(path))
    sfile = grid.species_tree_file(r["ils"], r["rep"])
    pre = f"{HERE}/data/{r['ils']}_{r['rep']}/{r['cond']}/{r['gt']}"
    row = {k: r[k] for k in ("ils", "rep", "cond", "gt", "density")}
    for name, extra in (("tqmc_n2", []), ("tqmc_n0", ["--norm_atax", "0"])):
        out = f"{pre}.{name}.tre"
        t = time.time()
        p = subprocess.run([f"{HERE}/bin/tree-qmc-q", "-i", f"{pre}.tre", "-o", out] + extra, capture_output=True)
        ok = p.returncode == 0 and os.path.exists(out)
        row[name] = tb.score(sfile, out) if ok else "FAIL"
        row[name + "_secs"] = round(time.time() - t, 1)
    row["ref"] = {m: (v if v == "FAIL" else v) for m, v in r["score"].items()
                  if m in ("astral", "calfill", "astrid2cal", "astrid2p", "bionjs")}
    return row

def main():
    paths = [p for p in sorted(glob.glob(f"{HERE}/results/grid/*.json")) if json.load(open(p))["rep"] >= 4]
    with Pool(8) as pool:
        rows = pool.map(run_one, paths)
    json.dump(rows, open(f"{HERE}/results/tqmc_genes.json", "w"), indent=1)

if __name__ == "__main__":
    main()
