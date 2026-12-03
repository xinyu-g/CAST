"""Control for "missing means far": the study-combination model with studies that are NOT clades (2026-11-08).

Identical to onekp.presence (outgroups, backbone with 20% of genes, equal split of the other genes, dropout 0.1)
except for the groups: the taxa are shuffled and cut into groups of exactly the sizes grid.cut_groups gives for
the clade model, so the amount and layout of missing data match the clade conditions and only the link between
missingness and the tree is broken. Conditions r2, r4, r8 on the NJMerge data (both heights, reps 1-10, true and
estimated gene trees, first 200 genes), with the fixed matrix (onekp.matrix collapses a degree-2 root).

Methods (nRF and nQD against the true species tree; nFN/nFP via metrics.fn_fp):
  astral      ASTRAL-III 5.7.8                     asteroid    Asteroid v1.0, 10 random starts
  njs         NJ* (ape)                            calfill     calibrated fill-in (CAST stage 1, corrected.astrid_py)
  tri         triangle fill + FastME               cast        Asteroid -t from the calfill tree
  cast_tri    Asteroid -t from the triangle-fill tree

  python njm_random_studies.py <NJMerge dir containing gene-trees/> [workers]   ->  results/full/njm_random_studies.json
"""
import json, os, random, subprocess, sys, time
from multiprocessing import Pool
import numpy as np
NJM_DIR = sys.argv[1]
WORKERS = int(sys.argv[2]) if len(sys.argv) > 2 else 4
sys.argv = [sys.argv[0], NJM_DIR, "10", "est,true"]  # njm and onekp parse argv at import
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import njm, onekp, grid, pilot, metrics, corrected as co, tree_free as tf

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = f"{HERE}/data/full/njm_rand"
ASTEROID = f"{HERE}/bin/asteroid_v1.0_start"


def random_presence(stree, gene_taxa, c, rng, labels=None, nbb=2):
    """onekp.presence with random groups of the clade model's sizes. If labels is a dict, it receives each gene's
    study ("backbone" or "study<k>"); this does not change the random draws (added 2026-11-18). nbb is the number of
    backbone taxa drawn from each group (2 in every 101-/201-taxon run; scaled with the number of taxa at 1000 taxa,
    2026-11-27)."""
    taxa = sorted(l.taxon.label for l in stree.leaf_node_iter())
    sizes = [len(S) for S in grid.cut_groups(stree, c)]
    shuffled = taxa[:]
    rng.shuffle(shuffled)
    sets, k = [], 0
    for s in sizes:
        sets.append(sorted(shuffled[k:k + s]))
        k += s
    pdm = stree.phylogenetic_distance_matrix()
    lab = {t.label: t for t in stree.taxon_namespace}
    studies = []
    for i, S in enumerate(sets):
        others = [(pdm(lab[S[0]], lab[O[0]]), j) for j, O in enumerate(sets) if j != i]
        out = set(rng.sample(sets[min(others)[1]], 2)) if others else set()
        studies.append(set(S) | out)
    backbone = set()
    for S in sets:
        backbone |= set(rng.sample(S, min(nbb, len(S))))
    order = list(range(len(gene_taxa)))
    rng.shuffle(order)
    nb = round(onekp.BACKBONE_FRAC * len(order))
    pres = {}
    for k, g in enumerate(order):
        study = backbone if k < nb else studies[(k - nb) % len(studies)]
        if labels is not None:
            labels[g] = "backbone" if k < nb else f"study{(k - nb) % len(studies)}"
        pres[g] = {t for t in sorted(study & gene_taxa[g]) if rng.random() >= pilot.DROPOUT}
    return pres, sizes


def run_one(job):
    ils, rep, kind, c = job
    d = f"{OUT}/{ils}_{rep}_{kind}_r{c}"
    if os.path.exists(f"{d}/row.json"):
        return json.load(open(f"{d}/row.json"))
    os.makedirs(d, exist_ok=True)
    st, gts, taxa = njm.load(ils, rep, kind)
    sfile = f"{d}/species.tre"
    open(sfile, "w").write(onekp.clean(st) + "\n")
    gene_taxa = [{l.taxon.label for l in t.leaf_node_iter()} for t in gts]
    pres, sizes = random_presence(st, gene_taxa, c, random.Random(f"njm-rand-{ils}-{rep}-{kind}-r{c}"))
    gf = f"{d}/genes.tre"
    onekp.write_genes(gts, pres, gf)
    D, N = onekp.matrix(gf, taxa)
    off = ~np.eye(len(taxa), dtype=bool)
    co.write_csv(f"{d}/m.D.csv", D, taxa)
    row = {"ils": ils, "rep": rep, "gt": kind, "cond": f"r{c}", "groups": sizes,
           "genes_used": sum(len(s) >= 4 for s in pres.values()), "pairs": onekp.pairs(pres),
           "missing_frac": round(float(np.isnan(D[off]).mean()), 3), "trees": {}, "secs": {}}
    t = time.time()
    row["trees"]["njs"] = pilot.distance_methods(D, N, taxa, f"{d}/m").get("njs")
    row["secs"]["njs"] = round(time.time() - t, 2)
    t = time.time()
    subprocess.run(f"{pilot.ASTRAL3} -i {gf} -o {d}/m.astral.tre 2> {d}/m.astral.log", shell=True)
    row["trees"]["astral"], row["secs"]["astral"] = f"{d}/m.astral.tre", round(time.time() - t, 2)
    t = time.time()
    subprocess.run([ASTEROID, "-i", gf, "-p", f"{d}/m.asteroid", "-r", "10"], capture_output=True)
    row["trees"]["asteroid"], row["secs"]["asteroid"] = f"{d}/m.asteroid.bestTree.newick", round(time.time() - t, 2)
    t = time.time()
    row["trees"]["calfill"] = co.astrid_py(D, taxa, f"{d}/m.calpy")
    row["secs"]["calfill"] = round(time.time() - t, 2)
    t = time.time()
    F, fb = tf.triangle_fill(D)
    row["tri_fallback_pairs"] = int(fb)
    row["trees"]["tri"] = tf.fastme(F, taxa, f"{d}/m.tri")
    row["secs"]["tri"] = round(time.time() - t, 2)
    for m, start in (("cast", "calfill"), ("cast_tri", "tri")):
        st_file = row["trees"][start]
        if not metrics.ok(st_file):
            row["trees"][m] = None
            continue
        t = time.time()
        subprocess.run([ASTEROID, "-i", gf, "-p", f"{d}/m.{m}", "-t", st_file], capture_output=True)
        row["trees"][m], row["secs"][m] = f"{d}/m.{m}.bestTree.newick", round(time.time() - t, 2)
    row["score"] = {}
    for m, f in row["trees"].items():
        s = metrics.score(f, sfile, taxa)
        row["score"][m] = s if s == "FAIL" else s | metrics.fn_fp(f, sfile, taxa)
    json.dump(row, open(f"{d}/row.json", "w"), indent=1)
    print(json.dumps({"run": os.path.basename(d), "missing": row["missing_frac"],
                      "nRF": {m: (v if v == "FAIL" else v["nRF"]) for m, v in row["score"].items()}}), flush=True)
    return row


def main():
    jobs = [(ils, rep, kind, c) for ils in ("10M", "500K") for rep in range(1, 11)
            for kind in ("est", "true") for c in (2, 4, 8)]
    only = os.environ.get("RS_ONLY")
    if only:
        jobs = [j for j in jobs if f"{j[0]}_{j[1]}_{j[2]}_r{j[3]}" in only.split(",")]
    print(len(jobs), "datasets", flush=True)
    with Pool(WORKERS) as pool:
        rows = pool.map(run_one, jobs)
    if not only:
        json.dump(rows, open(f"{HERE}/results/full/njm_random_studies.json", "w"), indent=1)


if __name__ == "__main__":
    main()
