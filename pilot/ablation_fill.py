"""Ablation: same fill + FastME pipeline as corrected.py's U variant, with raw (uncalibrated) fill."""
import glob, json, os, subprocess, sys
from multiprocessing import Pool
import numpy as np
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import corrected as co, grid, test_bridge as tb

HERE = os.path.dirname(os.path.abspath(__file__))

def run_one(path):
    r = json.load(open(path))
    ils, rep, cond, kind = r["ils"], r["rep"], r["cond"], r["gt"]
    sfile = grid.species_tree_file(ils, rep)
    base = f"{HERE}/data/{ils}_{rep}/{cond}"
    taxa = sorted(x.taxon.label for x in dendropy.Tree.get(data=grid.pilot.strip_species(open(sfile).read()), schema="newick").leaf_node_iter())
    G, P = co.gene_matrices(f"{base}/{kind}.tre", taxa)
    M, B = co.node_branches(f"{base}/{kind}.astrid2p.tre", taxa)
    FT = M.sum(axis=0).reshape(len(taxa), len(taxa))
    D = co.average(G)
    pre = f"{base}/corr_{kind}/Uraw"
    co.write_csv(pre + ".D.csv", D, taxa)
    co.write_csv(pre + ".F.csv", FT, taxa)  # raw tree distances, as ASTRID-2 fills
    subprocess.run(["Rscript", f"{HERE}/corrected_trees.R", pre + ".D.csv", pre + ".F.csv", pre], capture_output=True)
    return {"ils": ils, "rep": rep, "cond": cond, "gt": kind, "raw_fill": tb.score(sfile, pre + ".fillfme.tre")["nRF"]}

if __name__ == "__main__":
    paths = [p for p in sorted(glob.glob(f"{HERE}/results/grid/*.json"))
             if json.load(open(p))["rep"] <= 3 and "uniform40" not in p]
    with Pool(6) as pool:
        rows = pool.map(run_one, paths)
    json.dump(rows, open(f"{HERE}/results/ablation_fill.json", "w"), indent=1)
