"""Secondary check at c = 2 on the 26-taxon data of Nute et al. 2018 (Illinois Data Bank
doi:10.13012/B2IDB-7735354_V1, "full" conditions): tree heights 2M (moderate ILS) and 500K (high ILS),
speciation rate 1e-6. Uses njm.py with the first 200 true or RAxML gene trees of each replicate, in the
conditions "full", "c2" and "u2".

  python nute.py <dir containing 25tax-1000gen-...-full/> [reps] [gt kinds]
"""
import os, sys, json
from multiprocessing import Pool
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import njm

HERE = njm.HERE
njm.OUT = f"{HERE}/data/full/nute"
njm.RESULTS = f"{HERE}/results/full/nute.json"
njm.FILES = {"est": "raxml-genes.tre", "true": "true-genes.tre"}
ILS = {"2M": "moderate", "500K": "high"}

def load(ils, rep, kind):
    d = f"{njm.SRC[:-len('/gene-trees')]}/25tax-1000gen-0bps-{ils}-1E-6-full/{rep:02d}"
    tns = dendropy.TaxonNamespace()
    st = dendropy.Tree.get(path=f"{d}/true-species.tre", schema="newick", taxon_namespace=tns, rooting="force-rooted")
    lines = [l for l in open(f"{d}/{njm.FILES[kind]}") if l.strip()][:njm.NGENES]
    gts = [dendropy.Tree.get(data=l, schema="newick", taxon_namespace=tns, rooting="force-unrooted") for l in lines]
    for t in tns:
        t.label = f"t{int(t.label):03d}"
    return st, gts, sorted(t.label for t in tns)

njm.load = load

def main():
    jobs = [(ils, rep, kind, cond) for ils in ILS for rep in range(1, njm.REPS + 1)
            for kind in njm.KINDS for cond in ("full", "c2", "u2")]
    with Pool(4) as pool:
        rows = pool.map(njm.run_one, jobs)
    os.makedirs(os.path.dirname(njm.RESULTS), exist_ok=True)
    json.dump(rows, open(njm.RESULTS, "w"), indent=1)

if __name__ == "__main__":
    main()
