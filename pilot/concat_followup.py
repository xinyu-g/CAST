"""Follow-up to steps 2 and 3.

  python concat_followup.py astral   ASTRAL-III with the concatenation (FastTree) tree as an extra species
                                     tree, alone and together with the step-3 extra trees (estimated gene
                                     trees, evaluation replicates 4-13)
  python concat_followup.py iqtree   full IQ-TREE (GTR+G, standard search) on moderate-ILS replicate 4:
                                     the nine study-combination conditions and the uniform control
"""
import glob, json, os, subprocess, sys, time
from multiprocessing import Pool
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid, pilot, test_bridge as tb

HERE = os.path.dirname(os.path.abspath(__file__))

def binary_newick(path):
    t = dendropy.Tree.get(path=path, schema="newick", rooting="force-rooted", preserve_underscores=True)
    t.resolve_polytomies(limit=2)  # ASTRAL -f needs binary trees, including the root
    return t.as_string(schema="newick", suppress_edge_lengths=True, suppress_internal_node_labels=True,
                       suppress_rooting=True).strip()

def astral_one(path):
    r = json.load(open(path))
    base = f"{HERE}/data/{r['ils']}_{r['rep']}/{r['cond']}"
    pre = f"{base}/est"
    sfile = grid.species_tree_file(r["ils"], r["rep"])
    concat = f"{base}/concat.fasttree.tre"
    row = {k: r[k] for k in ("ils", "rep", "cond", "density")}
    row["astral"] = r["score"]["astral"]["nRF"]
    row["concat"] = tb.score(sfile, concat)["nRF"]
    earlier = [f for f in (f"{pre}.astrid2cal.tre", f"{pre}.calfill.fillfme.tre", f"{pre}.tqmc_n2.tre") if os.path.exists(f)]
    for name, trees in (("astral_concat", [concat]), ("astral_concat_all", [concat] + earlier)):
        extra = f"{pre}.extra_{name}.tre"
        open(extra, "w").write("".join(binary_newick(f) + "\n" for f in trees))
        out = f"{pre}.{name}.tre"
        subprocess.run(f"{pilot.ASTRAL3} -i {pre}.tre -f {extra} -o {out} 2> {pre}.{name}.log", shell=True)
        row[name] = tb.score(sfile, out)["nRF"] if os.path.exists(out) and os.path.getsize(out) > 0 else "FAIL"
    return row

def run_astral():
    paths = [p for p in sorted(glob.glob(f"{HERE}/results/grid/*_est.json")) if json.load(open(p))["rep"] >= 4]
    with Pool(5) as pool:
        rows = pool.map(astral_one, paths)
    json.dump(rows, open(f"{HERE}/results/astral_concat.json", "w"), indent=1)

def run_iqtree():
    rows = []
    for cond in grid.CONDS:
        base = f"{HERE}/data/mod_4/{grid.cname(cond)}"
        prefix = f"{base}/concat.iqfull"
        t = time.time()
        subprocess.run(f"iqtree -s {base}/concat.fa -m GTR+G -T 8 --prefix {prefix} -redo -quiet", shell=True, capture_output=True)
        sfile = grid.species_tree_file("mod", 4)
        f = prefix + ".treefile"
        g = json.load(open(f"{HERE}/results/grid/mod_4_{grid.cname(cond)}_est.json"))["score"]
        row = {"cond": grid.cname(cond), "secs": round(time.time() - t),
               "iqtree_full": tb.score(sfile, f)["nRF"] if os.path.exists(f) else "FAIL",
               "fasttree": tb.score(sfile, f"{base}/concat.fasttree.tre")["nRF"],
               "iqtree_fast": tb.score(sfile, f"{base}/concat.iqfast.treefile")["nRF"] if os.path.exists(f"{base}/concat.iqfast.treefile") else None,
               "astral_est": g["astral"]["nRF"]}
        rows.append(row); print(json.dumps(row), flush=True)
        json.dump(rows, open(f"{HERE}/results/iqtree_full.json", "w"), indent=1)

if __name__ == "__main__":
    {"astral": run_astral, "iqtree": run_iqtree}[sys.argv[1]]()
