"""Step 2: concatenation (supermatrix ML) on the evaluation datasets.

For each (ILS, replicate, condition) in replicates 4-13, the retained taxa of every gene with at least
four taxa (the same genes the summary methods saw) are concatenated, with gaps for absent taxa.
FastTreeMP (GTR+Gamma) runs on every supermatrix; IQ-TREE -fast (GTR+G) runs on replicate 4 as a check.
"""
import glob, json, os, random, subprocess, sys, time
from multiprocessing import Pool
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid, pilot, test_bridge as tb

HERE = os.path.dirname(os.path.abspath(__file__))
CONDS = grid.CONDS + grid.NUTE_CONDS

def supermatrix(ils, rep, cond):
    out = f"{HERE}/data/{ils}_{rep}/{grid.cname(cond)}/concat.fa"
    if os.path.exists(out):
        return out
    sfile = grid.species_tree_file(ils, rep)
    stree = dendropy.Tree.get(data=pilot.strip_species(open(sfile).read()), schema="newick")
    taxa = sorted(l.taxon.label for l in stree.leaf_node_iter())
    p = grid.presence(stree, taxa, cond, random.Random(f"{ils}-{rep}-{grid.cname(cond)}"))
    pres = p[0] if isinstance(p, tuple) else p
    rows = {t: [] for t in taxa}
    for g, keep in pres.items():
        if len(keep) < 4:
            continue
        seqs = json.load(open(f"{HERE}/data/{ils}_{rep}/aln/g{g + 1}.json"))
        L = len(next(iter(seqs.values())))
        for t in taxa:
            rows[t].append(seqs[t] if t in keep else "-" * L)
    open(out, "w").write("".join(f">{t}\n{''.join(rows[t])}\n" for t in taxa))
    return out

def fasttree(args):
    ils, rep, cond = args
    fa = supermatrix(ils, rep, cond)
    tre = fa.replace(".fa", ".fasttree.tre")
    t = time.time()
    subprocess.run(f"FastTreeMP -nt -gtr -gamma -quiet {fa} > {tre}", shell=True, capture_output=True,
                   env={**os.environ, "OMP_NUM_THREADS": "2"})
    return {"ils": ils, "rep": rep, "cond": grid.cname(cond), "fasttree": tb.score(grid.species_tree_file(ils, rep), tre),
            "fasttree_secs": round(time.time() - t, 1)}

def iqtree(ils, rep, cond):
    fa = supermatrix(ils, rep, cond)
    prefix = fa.replace(".fa", ".iqfast")
    t = time.time()
    subprocess.run(f"iqtree -s {fa} -m GTR+G -fast -T 8 --prefix {prefix} -redo -quiet", shell=True, capture_output=True)
    f = prefix + ".treefile"
    return (tb.score(grid.species_tree_file(ils, rep), f) if os.path.exists(f) else "FAIL"), round(time.time() - t, 1)

def main():
    jobs = [(ils, rep, cond) for ils in grid.ILS for rep in range(4, 14) for cond in CONDS]
    with Pool(5) as pool:
        rows = pool.map(fasttree, jobs)
    json.dump(rows, open(f"{HERE}/results/concat.json", "w"), indent=1)
    for row in rows:
        if row["rep"] == 4:
            cond = next(c for c in CONDS if grid.cname(c) == row["cond"])
            row["iqtree_fast"], row["iqtree_secs"] = iqtree(row["ils"], 4, cond)
            json.dump(rows, open(f"{HERE}/results/concat.json", "w"), indent=1)
            print(json.dumps(row), flush=True)

if __name__ == "__main__":
    main()
