"""ASTRAL-III with the true species tree added to its search space (-f), on the locus-overlap conditions
and their o = 0 counterparts (evaluation replicates): how much of ASTRAL's error is search failure?"""
import collections, glob, json, os, statistics as st, subprocess, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid, pilot, step3, test_bridge as tb

HERE = os.path.dirname(os.path.abspath(__file__))

def one(p):
    r = json.load(open(p))
    pre = f"{HERE}/data/{r['ils']}_{r['rep']}/{r['cond']}/{r['gt']}"
    orc = pre + ".extra_oracle.tre"
    open(orc, "w").write(open(step3.true_tree(r["ils"], r["rep"])).read().strip() + "\n")
    subprocess.run(f"{pilot.ASTRAL3} -i {pre}.tre -f {orc} -o {pre}.astral_oracle.tre 2> {pre}.astral_oracle.log", shell=True)
    return {"cond": r["cond"], "gt": r["gt"], "astral": r["score"]["astral"]["nRF"],
            "oracle": tb.score(grid.species_tree_file(r["ils"], r["rep"]), pre + ".astral_oracle.tre")["nRF"]}

if __name__ == "__main__":
    paths = [p for p in glob.glob(f"{HERE}/results/grid/*.json")
             if json.load(open(p))["rep"] >= 4 and (json.load(open(p))["cond"] in ("c4_b0", "c8_b0") or "_o0" in json.load(open(p))["cond"])]
    with Pool(6) as pool:
        rows = pool.map(one, paths)
    json.dump(rows, open(f"{HERE}/results/oracle_overlap.json", "w"), indent=1)
    g = collections.defaultdict(list)
    for r in rows:
        g[r["cond"]].append(r)
    for c in sorted(g):
        print(f"{c:12s} n={len(g[c])} ASTRAL {st.mean(r['astral'] for r in g[c]):.3f} | "
              f"with true tree in search space {st.mean(r['oracle'] for r in g[c]):.3f}")
