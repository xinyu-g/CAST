"""NJMerge simulations (Molloy & Warnow 2018, Illinois Data Bank doi:10.13012/B2IDB-1424746_V1): 101 taxa,
species tree heights 10M (lower ILS) and 500K (higher ILS).

The first 200 FastTree exon gene trees (or 200 true gene trees) of each replicate are used unpruned ("full"),
pruned under the study-combination model with c = 2, 4, 8 ("c2", "c4", "c8"), and pruned under the uniform
control matched on taxon pairs at c = 2 only ("u2"). Methods are scored against the true species tree by nRF,
nQD and recovery of within- and between-group edges (groups from the c condition; "u2" and "full" use the
c = 2 groups). On study-combination data, the H1b counterfactual uses the unpruned gene trees of the same
kind with the same missing entries; besides NJ*, BioNJ* and MVR*, calibrated fill-in is run on it with the
starting tree from the pruned data so that it always returns a tree. The H1a masks are run there too.

  python njm.py <dir containing gene-trees/> [reps] [gt kinds, comma-separated]
"""
import json, os, random, sys
from multiprocessing import Pool
import numpy as np
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid, metrics, onekp, pilot, corrected as co  # onekp's module-level argv parsing is harmless here

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.realpath(sys.argv[1]) + "/gene-trees"
REPS = int(sys.argv[2]) if len(sys.argv) > 2 else 3
KINDS = sys.argv[3].split(",") if len(sys.argv) > 3 else ["est"]
OUT = f"{HERE}/data/full/njm"
RESULTS = f"{HERE}/results/full/njm.json"
CONDS = ("full", "c2", "c4", "c8", "u2")
NGENES = 200
FILES = {"est": "fasttree-exon.tre", "true": "true-genes.tre"}

def load(ils, rep, kind):
    d = f"{SRC}/100tax-3000gen-{ils}/{rep:02d}"
    tns = dendropy.TaxonNamespace()
    st = dendropy.Tree.get(path=f"{d}/true-species.tre", schema="newick", taxon_namespace=tns, rooting="force-rooted")
    lines = [l for l in open(f"{d}/{FILES[kind]}") if l.strip()][:NGENES]
    gts = [dendropy.Tree.get(data=l, schema="newick", taxon_namespace=tns, rooting="force-unrooted") for l in lines]
    for t in tns:  # numeric labels -> t### so that every tool reads them as names
        t.label = f"t{int(t.label):03d}"
    return st, gts, sorted(t.label for t in tns)

def run_one(job):
    ils, rep, kind, cond = job
    d = f"{OUT}/{ils}_{rep}_{kind}_{cond}"
    if os.path.exists(f"{d}/row.json"):
        return json.load(open(f"{d}/row.json"))
    os.makedirs(d, exist_ok=True)
    st, gts, taxa = load(ils, rep, kind)
    sfile = f"{d}/species.tre"
    open(sfile, "w").write(onekp.clean(st) + "\n")
    gene_taxa = [{l.taxon.label for l in t.leaf_node_iter()} for t in gts]
    c = 2 if cond == "full" else int(cond[1:])
    groups = grid.cut_groups(st, c)
    try:
        sp, sizes = onekp.presence(st, gene_taxa, c, random.Random(f"njm-{ils}-{rep}-{kind}-c{c}"))
    except onekp.TooFewGroups as e:
        if cond != "full":
            row = {"ils": ils, "rep": rep, "gt": kind, "cond": cond, "excluded": str(e)}
            json.dump(row, open(f"{d}/row.json", "w"), indent=1)
            print(json.dumps(row), flush=True)
            return row
        sp, groups = None, None  # the unpruned run does not need groups; edge types are then not reported
    if cond == "full":
        pres, sizes = dict(enumerate(gene_taxa)), None
    elif cond.startswith("c"):
        pres = sp
    else:
        pres, sizes = onekp.uniform(gene_taxa, onekp.pairs(sp), random.Random(f"njm-{ils}-{rep}-{kind}-u{c}")), None
    gf = f"{d}/genes.tre"
    onekp.write_genes(gts, pres, gf)
    D, N = onekp.matrix(gf, taxa)
    off = ~np.eye(len(taxa), dtype=bool)
    row = {"ils": ils, "rep": rep, "gt": kind, "cond": cond, "groups": sizes,
           "genes_used": sum(len(s) >= 4 for s in pres.values()), "pairs": onekp.pairs(pres),
           "missing_frac": round(float(np.isnan(D[off]).mean()), 3)}
    score = lambda f: metrics.score(f, sfile, taxa, groups)
    trees, row["secs"] = onekp.run_methods(gf, D, N, taxa, f"{d}/m")
    row["score"] = {m: score(f) for m, f in trees.items()}
    if cond.startswith("c"):
        full = [gts[g] for g, keep in sorted(pres.items()) if len(keep) >= 4]
        Dc, _ = onekp.matrix(gf, taxa, counterfactual_from=full)
        cf = pilot.distance_methods(Dc, N, taxa, f"{d}/cf")
        if metrics.ok(trees.get("astrid2p")):
            FT = co.internode(trees["astrid2p"], taxa)
            cf["calfill"] = co.build_trees(Dc, FT, taxa, f"{d}/cf.calfill")["fillfme"]
        row["score_counterfactual"] = {m: score(f) for m, f in cf.items()}
        row["masked"] = onekp.masked_runs(D, N, groups, taxa, f"{d}/mask", random.Random(f"njm-{ils}-{rep}-{kind}-{cond}-mask"))
        for v in row["masked"].values():
            v["score"] = {m: score(f) for m, f in v.pop("trees").items()}
    json.dump(row, open(f"{d}/row.json", "w"), indent=1)
    nrf = lambda sc: {m: (v if v == "FAIL" else v["nRF"]) for m, v in sc.items()}
    print(json.dumps({k: row[k] for k in ("ils", "rep", "gt", "cond", "missing_frac")} | {"nRF": nrf(row["score"])}
                     | ({"cf": nrf(row["score_counterfactual"])} if "score_counterfactual" in row else {})), flush=True)
    return row

def main():
    jobs = [(ils, rep, kind, cond) for ils in ("10M", "500K") for rep in range(1, REPS + 1)
            for kind in KINDS for cond in CONDS]
    with Pool(4) as pool:
        rows = pool.map(run_one, jobs)
    os.makedirs(os.path.dirname(RESULTS), exist_ok=True)
    json.dump(rows, open(RESULTS, "w"), indent=1)

if __name__ == "__main__":
    main()
