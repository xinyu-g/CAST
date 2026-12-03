"""Scaling series on ASTRAL-II Dataset II (Mirarab & Warnow 2015; Dryad doi:10.6076/D10C7C), 2026-11-28.

Dataset II fixes the species-tree shape (height 2M generations, speciation rate 1e-6) and varies the number of taxa
(10, 50, 100, 200, 500, 1000); here 100, 200, 500 and 1000 ingroup taxa (plus one outgroup), replicates 01-10, the
first NG (1000) FastTree gene trees of each replicate (estimatedgenetre.gz). Everything else is njm1000_pilot.run_one:
conditions full and c<k> (study combination), CAST with its two starts, the study refinement on c<k>, and the slow
baselines in METHODS (default here: astral = ASTRAL-III only).

  python astral2_scale.py <dir with model.N.2000000.0.000001/> [workers] [conds] [sizes] [reps]
      ->  data/full/astral2_scale/<n><N>_<rep>_est_<cond>/row.json, results/full/astral2_scale.json
"""
import gzip, json, os, sys, glob
os.environ.setdefault("METHODS", "astral")
ARGS = sys.argv[1:]
DATA = os.path.realpath(ARGS[0])
WORKERS = int(ARGS[1]) if len(ARGS) > 1 else 4
CONDS = (ARGS[2] if len(ARGS) > 2 else "full,c4").split(",")
SIZES = [int(x) for x in (ARGS[3] if len(ARGS) > 3 else "100,200,500,1000").split(",")]
REPS = [int(x) for x in (ARGS[4] if len(ARGS) > 4 else "1,2,3,4,5,6,7,8,9,10").split(",")]
sys.argv = [sys.argv[0], DATA, str(WORKERS), ",".join(CONDS), ",".join(map(str, REPS))]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dendropy
import njm1000_pilot as P
from multiprocessing import Pool

P.OUT = f"{P.HERE}/data/full/astral2_scale"
P.RES = f"{P.HERE}/results/full/astral2_scale.json"


def load(ils, rep):
    """ils is 'n<N>'; returns the species tree, the first NG gene trees and the sorted taxon labels."""
    d = f"{DATA}/model.{int(ils[1:])}.2000000.0.000001/{rep:02d}"
    tns = dendropy.TaxonNamespace()
    st = dendropy.Tree.get(path=f"{d}/s_tree.trees", schema="newick", taxon_namespace=tns, rooting="force-rooted")
    gz = f"{d}/estimatedgenetre.gz"  # the 500-taxon replicates are stored uncompressed in the deposit
    with (gzip.open(gz, "rt") if os.path.exists(gz) else open(f"{d}/estimatedgenetre")) as f:
        lines = [l for l in f if l.strip()][:P.NG]
    gts = [dendropy.Tree.get(data=l, schema="newick", taxon_namespace=tns, rooting="force-unrooted") for l in lines]
    species = {l.taxon.label for l in st.leaf_node_iter()}
    assert len(tns) == len(species), (len(tns), len(species))  # gene-tree labels must all be species labels
    for t in tns:  # numeric labels -> t#### so that every tool reads them as names
        t.label = f"t{int(t.label):04d}"
    return st, gts, sorted(t.label for t in tns)


P.load = load


def main():
    os.nice(19)
    jobs = [(f"n{n}", rep, cond) for n in SIZES for rep in REPS for cond in CONDS]
    with Pool(WORKERS, initializer=P.init_worker) as pool:
        pool.map(P.run_one, jobs, chunksize=1)
    rows = [json.load(open(f)) for f in sorted(glob.glob(f"{P.OUT}/*/row.json"))]
    os.makedirs(os.path.dirname(P.RES), exist_ok=True)
    json.dump(rows, open(P.RES, "w"), indent=1)


if __name__ == "__main__":
    main()
