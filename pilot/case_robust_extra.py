"""Leave-one-locus-out jackknife for the remaining methods (2026-11-30), as an add-on to case_robust.py.

case_robust.py ran CAST (both starts, SP-tree, Cal-tree), ASTRAL-III and Asteroid -r 10 on each jackknife
replicate. This script reruns the other methods of the case studies on the SAME replicate gene-tree files
(data/full/<ds>/rob/jk_<locus>.genes.tre) and scores them the same way (case_robust.evaluate): NJ*, BioNJ*, MVR*
(pilot.distance_methods), ASTRID-2 with the observed-entries fix (grid.run_astrid2, astrid2p), ASTRAL-IV
(case_study.run_astral4) and the triangle fill + FastME (tree_free).

  python case_robust_extra.py [WORKERS]  ->  results/full/case_robust_extra.jsonl (finished jobs are skipped)
"""
import json, os, sys, time
from multiprocessing import Pool
WORKERS = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 4
sys.argv = sys.argv[:1] + ["/nonexistent", "1"]  # onekp parses argv at import
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import dendropy
import onekp, pilot, grid, case_study, tree_free as tf
from case_robust import DATASETS, labels, groups_for, evaluate

# this file's own directory (not resolved), so a symlink without spaces can be used: pilot.distance_methods
# passes paths through an unquoted shell command
HERE = os.path.dirname(os.path.abspath(__file__))

OUT = f"{HERE}/results/full/case_robust_extra.jsonl"


def job(spec):
    ds, x = spec
    d = f"{HERE}/data/full/{ds}"
    loci = sorted(os.path.basename(p)[:-3] for p in os.listdir(d) if p.endswith(".fa"))
    pre = f"{d}/rob/jk_{loci[x]}"
    gf, ref = f"{pre}.genes.tre", f"{pre}.reference.tre"
    t0 = time.time()
    keep = [l for l in open(gf) if l.strip()]
    ids = sorted({l.taxon.label for t in keep for l in dendropy.Tree.get(data=t, schema="newick").leaf_node_iter()})
    D, N = onekp.matrix(gf, ids)
    trees = dict(pilot.distance_methods(D, N, ids, f"{pre}.x"))
    ok = grid.run_astrid2(grid.ASTRID2["astrid2p"], gf, f"{pre}.x.astrid2p.tre")
    trees["astrid2p"] = f"{pre}.x.astrid2p.tre" if ok is not None else None
    trees["astral4"], _ = case_study.run_astral4(gf, f"{pre}.x.astral4.tre")
    F, _ = tf.triangle_fill(D)
    trees["tri"] = tf.fastme(F, ids, f"{pre}.x.tri")
    trees = {m: t for m, t in trees.items() if m in ("njs", "bionjs", "mvrs", "astrid2p", "astral4", "tri")}
    row = {"kind": "jack", "ds": ds, "x": x, "dropped": loci[x], "taxa": len(ids)}
    row["score"] = evaluate({m: (t or "/nonexistent") for m, t in trees.items()}, ids, ref,
                            groups_for(ids, labels(ds)))
    row["secs"] = round(time.time() - t0)
    return row


def main():
    done = set()
    if os.path.exists(OUT):
        done = {(r["ds"], r["x"]) for r in map(json.loads, open(OUT))}
    jobs = []
    for ds in DATASETS:
        n = len([p for p in os.listdir(f"{HERE}/data/full/{ds}") if p.endswith(".fa")])
        jobs += [(ds, k) for k in range(n)]
    jobs = [j for j in jobs if j not in done]
    print(f"{len(jobs)} jobs, {WORKERS} workers", flush=True)
    with Pool(WORKERS) as pool, open(OUT, "a") as f:
        for row in pool.imap_unordered(job, jobs):
            f.write(json.dumps(row) + "\n")
            f.flush()
            print(json.dumps({k: row[k] for k in ("ds", "x", "secs")}), flush=True)


if __name__ == "__main__":
    main()
