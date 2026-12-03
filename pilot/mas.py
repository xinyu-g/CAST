"""Prototype: missingness-aware first stages for CAST (research thread, 2026-11-08).

Under study combination a pair of taxa has a distance only if the two were sampled together, so the missingness
pattern itself says which taxa belong together. Two first stages that use it:

  blocks   the taxon sets of the source studies appear as maximal cliques of the graph of observed pairs. Each
           clique with at least 4 taxa gets a FastME tree (NNI + SPR) from its complete submatrix, so no entry is
           imputed. The block trees are merged by TREE-QMC (bin/tree-qmc-q, v3.0.4), which accepts input trees
           with missing taxa; any polytomy is resolved at random (seeded) so that Asteroid can start from it.
  spfill   shortest-path fill: a missing d_uv becomes the length of the shortest path between u and v in the graph
           of observed distances, the largest value consistent with a metric (the greatest metric completion).
           The triangle fill uses only paths through one taxon and 2 * max(observed) where none exists. It is never
           below spfill where a one-taxon path exists (a longer path can exceed 2 * max) and need not be a metric;
           spfill uses 2 * max only for unconnected pairs. Then FastME.
Each is scored alone and as Asteroid's starting tree (CAST stage 2), against the triangle-fill start of
twostage_ablation_<ds>_fix.json on the same fixed-matrix mirror (data/full_fix).

  python mas.py njm|astral2 [workers]    ->  mas.json per run dir, results/full/mas_<ds>.json
"""
import json, os, random, re, subprocess, sys, time
from multiprocessing import Pool
import numpy as np
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid, metrics, corrected as co, tree_free as tf

HERE = os.path.dirname(os.path.abspath(__file__))
ASTEROID = f"{HERE}/bin/asteroid_v1.0_start"
TQMC = f"{HERE}/bin/tree-qmc-q"
BASE = {"njm": f"{HERE}/data/full_fix/njm", "astral2": f"{HERE}/data/full_fix/astral2"}
PAT = {"njm": r"^(10M|500K)_\d+_est_(c2|c4|c8|u2)$", "astral2": r"^(high|low)_\d+_est_(c2|c4|c8|u2)$"}


def maximal_cliques(adj):
    """Bron-Kerbosch with pivoting on a boolean adjacency matrix; returns a list of index sets."""
    nbr = [set(np.where(row)[0]) for row in adj]
    out = []
    def bk(R, P, X):
        if not P and not X:
            out.append(R)
            return
        u = max(P | X, key=lambda w: len(nbr[w] & P))
        for v in list(P - nbr[u]):
            bk(R | {v}, P & nbr[v], X & nbr[v])
            P = P - {v}
            X = X | {v}
    bk(set(), set(range(len(adj))), set())
    return out


def blocks(D, taxa, prefix, seed):
    O = ~np.isnan(D)
    np.fill_diagonal(O, False)
    cl = [sorted(c) for c in maximal_cliques(O) if len(c) >= 4]
    info = {"blocks": len(cl), "block_sizes": sorted((len(c) for c in cl), reverse=True)}
    covered = set().union(*map(set, cl)) if cl else set()
    if len(covered) < len(taxa):
        return None, info | {"uncovered": len(taxa) - len(covered)}
    lines = []
    for k, c in enumerate(cl):
        sub = [taxa[i] for i in c]
        t = tf.fastme(D[np.ix_(c, c)], sub, f"{prefix}.b{k}")
        if t is None:
            return None, info | {"error": f"FastME failed on block {k}"}
        lines.append(open(t).read().strip())
    open(f"{prefix}.blocks.tre", "w").write("\n".join(lines) + "\n")
    out = f"{prefix}.tqmc.tre"
    subprocess.run([TQMC, "-i", f"{prefix}.blocks.tre", "-o", out], capture_output=True)
    if not metrics.ok(out):
        return None, info | {"error": "TREE-QMC wrote no tree"}
    t = dendropy.Tree.get(path=out, schema="newick", preserve_underscores=True)
    if len(t.leaf_nodes()) < len(taxa):
        return None, info | {"error": "supertree misses taxa"}
    t.resolve_polytomies(rng=random.Random(seed))
    final = f"{prefix}.tre"
    open(final, "w").write(t.as_string(schema="newick", suppress_rooting=True, suppress_edge_lengths=True))
    return final, info


def spfill(D, taxa, prefix):
    n = len(D)
    W = np.where(np.isnan(D), np.inf, D)
    np.fill_diagonal(W, 0)
    for k in range(n):  # Floyd-Warshall
        W = np.minimum(W, W[:, k:k + 1] + W[k:k + 1, :])
    miss = np.isnan(D)
    np.fill_diagonal(miss, False)
    unreachable = int(np.isinf(W[miss]).sum() // 2)
    F = np.where(np.isinf(W), 2 * np.nanmax(D), W)
    F = np.where(miss, F, D)
    np.fill_diagonal(F, 0)
    tri, _ = tf.triangle_fill(D)
    info = {"unreachable_pairs": unreachable,
            "mean_over_triangle": round(float((F[miss] - tri[miss]).mean()), 3) if miss.any() else 0.0}
    return tf.fastme(F, taxa, prefix), info


def run_one(d):
    name = os.path.basename(d)
    path = f"{d}/mas.json"
    if os.path.exists(path):
        return json.load(open(path))
    row = json.load(open(f"{d}/row.json"))
    taxa = tf.read_taxa(d)
    D = tf.read_csv(f"{d}/m.D.csv")
    c = int(row["cond"][1]) if row["cond"].startswith("c") else 2
    groups = grid.cut_groups(dendropy.Tree.get(path=f"{d}/species.tre", schema="newick", rooting="force-rooted",
                                               preserve_underscores=True), c)
    out = {"run": name, "ils": row["ils"], "rep": row["rep"], "cond": row["cond"],
           "start": {}, "two": {}, "info": {}, "secs": {}}
    for m in ("blocks", "spfill"):
        t0 = time.time()
        pre = f"{d}/mas.{m}"
        st, info = blocks(D, taxa, pre, f"mas-{name}") if m == "blocks" else spfill(D, taxa, pre)
        out["info"][m], out["secs"][m] = info, round(time.time() - t0, 2)
        out["start"][m] = metrics.score(st, f"{d}/species.tre", taxa, groups)
        if st is None:
            out["two"][m] = "FAIL"
            continue
        subprocess.run([ASTEROID, "-i", f"{d}/genes.tre", "-p", f"{pre}.two", "-t", st], capture_output=True)
        out["two"][m] = metrics.score(f"{pre}.two.bestTree.newick", f"{d}/species.tre", taxa, groups)
    json.dump(out, open(path, "w"), indent=1)
    print(json.dumps({"run": name, "nRF": {f"{k}:{m}": (v if v == "FAIL" else v["nRF"])
                                           for k in ("start", "two") for m, v in out[k].items()}}), flush=True)
    return out


def main():
    ds = sys.argv[1]
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    dirs = sorted(f"{BASE[ds]}/{x}" for x in os.listdir(BASE[ds]) if re.match(PAT[ds], x))
    only = os.environ.get("MAS_ONLY")
    if only:
        dirs = [x for x in dirs if os.path.basename(x) in only.split(",")]
    print(len(dirs), "run dirs", flush=True)
    with Pool(workers) as pool:
        rows = pool.map(run_one, dirs)
    if not only:
        json.dump(rows, open(f"{HERE}/results/full/mas_{ds}.json", "w"), indent=1)


if __name__ == "__main__":
    main()
