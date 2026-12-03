"""Asteroid (Morel et al. 2023) on the evaluation datasets, with 10 and 30 random starting trees (best tree by
global induced length). VERSION=1.1 (built from source for x86_64) or 1.0 (release binary for macOS).
v1.1 breaks under the clade-based model of Nute et al. (nRF ~0.92 at 55% incomplete genes; v1.0 gives 0.04)."""
import glob, json, os, subprocess, sys, time
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid, test_bridge as tb

HERE = os.path.dirname(os.path.abspath(__file__))
VERSION = sys.argv[1] if len(sys.argv) > 1 else "1.1"
TAG = "" if VERSION == "1.1" else "_v" + VERSION.replace(".", "")

def run_one(path):
    r = json.load(open(path))
    pre = f"{HERE}/data/{r['ils']}_{r['rep']}/{r['cond']}/{r['gt']}"
    sfile = grid.species_tree_file(r["ils"], r["rep"])
    row = {k: r[k] for k in ("ils", "rep", "cond", "gt", "density")}
    for starts in (10, 30):
        prefix = f"{pre}.asteroid{TAG}_r{starts}"
        t = time.time()
        subprocess.run([f"{HERE}/bin/asteroid_v{VERSION}", "-i", f"{pre}.tre", "-p", prefix, "-r", str(starts)], capture_output=True)
        f = prefix + ".bestTree.newick"
        row[f"asteroid{TAG}_r{starts}"] = tb.score(sfile, f)["nRF"] if os.path.exists(f) else "FAIL"
        row[f"asteroid{TAG}_r{starts}_secs"] = round(time.time() - t, 1)
    row["ref"] = {m: (v if v == "FAIL" else v["nRF"]) for m, v in r["score"].items()
                  if m in ("astral", "calfill", "astrid2cal", "astrid2p", "bionjs", "njs", "mvrs")}
    return row

def main():
    paths = [p for p in sorted(glob.glob(f"{HERE}/results/grid/*.json")) if json.load(open(p))["rep"] >= 4]
    with Pool(8) as pool:
        rows = pool.map(run_one, paths)
    json.dump(rows, open(f"{HERE}/results/asteroid_eval{TAG}.json", "w"), indent=1)

if __name__ == "__main__":
    main()
