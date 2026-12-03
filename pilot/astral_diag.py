"""Step 1: is ASTRAL's error a search failure or an objective failure?

Score the true species tree and ASTRAL's own tree under ASTRAL's quartet objective (astral -q) on
the development datasets. If the true tree scores higher, ASTRAL's search missed a better-scoring
tree; if not, the quartets themselves favour the wrong tree.
"""
import glob, json, os, re, subprocess, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid, pilot

HERE = os.path.dirname(os.path.abspath(__file__))

def quartet_score(tree, genes, log):
    r = subprocess.run(f"{pilot.ASTRAL3} -q {tree} -i {genes} -o {log}.scored.tre 2> {log}", shell=True)
    txt = open(log).read()
    m = re.search(r"Final quartet score is: (\d+)", txt)
    n = re.search(r"Final normalized quartet score is: ([\d.]+)", txt)
    return (int(m.group(1)), float(n.group(1))) if m and n else (None, None)

def run_one(path):
    r = json.load(open(path))
    pre = f"{HERE}/data/{r['ils']}_{r['rep']}/{r['cond']}/{r['gt']}"
    true_tree = f"{HERE}/data/{r['ils']}_{r['rep']}/true_species.tre"
    if not os.path.exists(true_tree):
        txt = pilot.strip_species(open(grid.species_tree_file(r["ils"], r["rep"])).read())
        open(true_tree, "w").write(re.sub(r":[0-9.eE+-]+", "", txt))
    st, sn = quartet_score(true_tree, f"{pre}.tre", f"{pre}.q_true.log")
    at, an = quartet_score(f"{pre}.astral.tre", f"{pre}.tre", f"{pre}.q_astral.log")
    return {k: r[k] for k in ("ils", "rep", "cond", "gt", "density")} | {
        "astral_nRF": r["score"]["astral"]["nRF"], "score_true": st, "score_astral": at,
        "norm_true": sn, "norm_astral": an}

def main():
    paths = [p for p in sorted(glob.glob(f"{HERE}/results/grid/*.json"))
             if json.load(open(p))["rep"] <= 3 and os.path.basename(p).split("_")[2].startswith("c")]
    with Pool(6) as pool:
        rows = pool.map(run_one, paths)
    json.dump(rows, open(f"{HERE}/results/astral_diag.json", "w"), indent=1)

if __name__ == "__main__":
    main()
