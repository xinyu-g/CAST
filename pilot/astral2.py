"""Study-structured benchmark on the ASTRAL-II 201-taxon simulations (Mirarab & Warnow 2015).

Two ILS levels, both with 1000 genes per replicate:
  high  model.200.500000.0.000001 (height 500K, speciation rate 1e-6): FastTree gene trees
        downloads/simdata/astral2_S201/estimated/<cond>/<rep>/estimatedgenetre; true gene trees
        astral2_S201/extracted/<cond>/<rep>/truegenetrees; species tree extracted/<cond>/<rep>/s_tree.trees
  low   MC6H, model.200.10000000.0.0000001 (height 10M, rate 1e-7): re-estimated FastTree gene trees
        downloads/simdata/astral2_mc6h/<cond>/<rep>/g1000.trees and s_tree.trees (no true gene trees here)
Everything else is njm.run_one: conditions full, c2, c4, c8, u2; H1a masks; H1b counterfactual; all methods.

  python astral2.py <reps, e.g. 1-2 or 1,5> [gt kinds: est,true] [ils levels: high,low] [ngenes]
"""
import json, os, sys
from multiprocessing import Pool
import dendropy
ARGS = sys.argv[1:]
sys.argv = sys.argv[:1] + ["/nonexistent", "1"]  # njm and onekp parse argv at import (data dir, reps); unused here
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # abspath keeps /tmp/proj_pilot: pilot.py shells out unquoted
import njm
sys.argv = sys.argv[:1] + ARGS

HERE = njm.HERE
SIM = os.path.join(os.path.dirname(os.path.realpath(HERE)), "downloads", "simdata")
COND = {"high": "model.200.500000.0.000001", "low": "model.200.10000000.0.0000001"}
njm.OUT = f"{HERE}/data/full/astral2"
njm.RESULTS = f"{HERE}/results/full/astral2.json"

def reps_arg(s):
    if "-" in s:
        a, b = map(int, s.split("-")); return list(range(a, b + 1))
    return [int(x) for x in s.split(",")]

REPS = reps_arg(sys.argv[1])
KINDS = sys.argv[2].split(",") if len(sys.argv) > 2 else ["est"]
LEVELS = sys.argv[3].split(",") if len(sys.argv) > 3 else ["high", "low"]
njm.NGENES = int(sys.argv[4]) if len(sys.argv) > 4 else 1000

def paths(ils, rep, kind):
    r = f"{rep:02d}"
    if ils == "high":
        ext = f"{SIM}/astral2_S201/extracted/{COND[ils]}/{r}"
        genes = f"{SIM}/astral2_S201/estimated/{COND[ils]}/{r}/estimatedgenetre" if kind == "est" else f"{ext}/truegenetrees"
        return f"{ext}/s_tree.trees", genes
    if kind != "est":
        raise ValueError("MC6H has no true gene trees in downloads/")
    d = f"{SIM}/astral2_mc6h/{COND[ils]}/{r}"
    return f"{d}/s_tree.trees", f"{d}/g1000.trees"

def load(ils, rep, kind):
    sfile, gfile = paths(ils, rep, kind)
    tns = dendropy.TaxonNamespace()
    st = dendropy.Tree.get(path=sfile, schema="newick", taxon_namespace=tns, rooting="force-rooted")
    lines = [l for l in open(gfile) if l.strip()][:njm.NGENES]
    gts = [dendropy.Tree.get(data=l, schema="newick", taxon_namespace=tns, rooting="force-unrooted") for l in lines]
    species = {l.taxon.label for l in st.leaf_node_iter()}
    assert len(tns) == len(species) == 201, (len(tns), len(species))  # gene-tree labels must all be species labels
    for t in tns:  # numeric labels -> t### so that every tool reads them as names
        t.label = f"t{int(t.label):03d}"
    return st, gts, sorted(t.label for t in tns)

njm.load = load

def main():
    jobs = [(ils, rep, kind, cond) for ils in LEVELS for rep in REPS for kind in KINDS
            for cond in njm.CONDS if not (ils == "low" and kind == "true")]
    workers = int(os.environ.get("ASTRAL2_WORKERS", "4"))
    with Pool(workers) as pool:
        rows = pool.map(njm.run_one, jobs)
    os.makedirs(os.path.dirname(njm.RESULTS), exist_ok=True)
    old = json.load(open(njm.RESULTS)) if os.path.exists(njm.RESULTS) else []
    key = lambda r: (r["ils"], r["rep"], r["gt"], r["cond"])
    merged = {key(r): r for r in old} | {key(r): r for r in rows}
    json.dump(sorted(merged.values(), key=key), open(njm.RESULTS, "w"), indent=1)

if __name__ == "__main__":
    main()
