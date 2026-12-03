"""Matrix corrections for ASTRID under non-uniform taxon sampling across genes.

A  pruning correction (iterative): d~_g(i,j) = d_g(i,j) + [d_T(i,j) - d_T|S_g(i,j)], where T is the
   current species-tree estimate and T|S_g is T restricted to gene g's taxa. Distances count internal
   nodes on the path, as in ASTRID. Starts from fixed ASTRID-2; each round rebuilds T.
B  averaging weighted by the number of taxa in each gene.
C  one scale factor per gene: mean pairwise distance in T over mean pairwise distance in T|S_g.
Every corrected matrix is turned into a tree by BioNJ* and by "fill + FastME": missing entries are
filled from T after a linear calibration to the observed entries, then FastME with NNI and SPR.
"""
import glob, json, os, subprocess, sys
from multiprocessing import Pool
import numpy as np
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid, test_bridge as tb

HERE = os.path.dirname(os.path.abspath(__file__))
R_SCRIPT = r"""
suppressMessages(library(ape))
a <- commandArgs(TRUE)
D <- as.matrix(read.csv(a[1], row.names=1, check.names=FALSE))
Fl <- as.matrix(read.csv(a[2], row.names=1, check.names=FALSE))
tr <- tryCatch(bionjs(D), error=function(e) NULL)
if (!is.null(tr)) write.tree(tr, paste0(a[3], ".bionjs.tre"))
C <- ifelse(is.na(D), Fl, D); diag(C) <- 0
write.tree(fastme.bal(C, nni=TRUE, spr=TRUE), paste0(a[3], ".fillfme.tre"))
"""

def node_branches(tree_file, taxa):
    """Rows (v, c): pairs whose path passes through internal node v with third branch c; and the
    taxon membership of every such third branch. Returns (M [K, n*n], B [K, n])."""
    idx = {t: i for i, t in enumerate(taxa)}
    n = len(taxa)
    t = dendropy.Tree.get(path=tree_file, schema="newick", rooting="force-unrooted", preserve_underscores=True)
    t.collapse_basal_bifurcation()
    t.encode_bipartitions()
    alltaxa = set(range(n))
    below = {}
    for nd in t.postorder_node_iter():
        below[nd] = {idx[nd.taxon.label]} if nd.is_leaf() else set().union(*(below[c] for c in nd.child_nodes()))
    M, B = [], []
    for nd in t.internal_nodes():
        branches = [below[c] for c in nd.child_nodes()]
        if nd.parent_node is not None:
            branches.append(alltaxa - below[nd])
        for ci, third in enumerate(branches):
            m = np.zeros((n, n), dtype=np.float32)
            others = [b for k, b in enumerate(branches) if k != ci]
            for x in range(len(others)):
                for y in range(x + 1, len(others)):
                    ia, ib = np.array(sorted(others[x])), np.array(sorted(others[y]))
                    m[np.ix_(ia, ib)] = 1; m[np.ix_(ib, ia)] = 1
            M.append(m.ravel())
            bb = np.zeros(n, dtype=bool); bb[list(third)] = True
            B.append(bb)
    return np.array(M), np.array(B)

def restricted_distances(M, B, P):
    """Internal nodes on each path in T restricted to each gene's taxa. P: genes x n presence."""
    hits = (P.astype(np.float32) @ B.T.astype(np.float32)) > 0  # genes x K: third branch has a sampled taxon
    n = P.shape[1]
    return (hits.astype(np.float32) @ M).reshape(len(P), n, n)

def gene_matrices(gt_file, taxa):
    cache = gt_file + ".genes.npz"
    if os.path.exists(cache):
        z = np.load(cache); return z["G"], z["P"]
    idx = {t: i for i, t in enumerate(taxa)}
    lines = [l for l in open(gt_file) if l.strip()]
    n = len(taxa)
    G = np.full((len(lines), n, n), np.nan, dtype=np.float32)
    P = np.zeros((len(lines), n), dtype=bool)
    for g, line in enumerate(lines):
        t = dendropy.Tree.get(data=line, schema="newick", rooting="force-unrooted")
        t.collapse_basal_bifurcation()
        for e in t.postorder_edge_iter():
            e.length = 1.0
        pdm = t.phylogenetic_distance_matrix()
        leaves = [x.taxon for x in t.leaf_node_iter()]
        ix = [idx[x.label] for x in leaves]
        P[g, ix] = True
        for a in range(len(leaves)):
            for b in range(a + 1, len(leaves)):
                G[g, ix[a], ix[b]] = G[g, ix[b], ix[a]] = pdm.distance(leaves[a], leaves[b]) - 1
    np.savez_compressed(cache, G=G, P=P)
    return G, P

def average(G, weights=None):
    w = np.ones(len(G)) if weights is None else weights
    present = ~np.isnan(G)
    num = np.nansum(G * w[:, None, None], axis=0)
    den = (present * w[:, None, None]).sum(axis=0)
    D = np.where(den > 0, num / np.maximum(den, 1e-12), np.nan)
    np.fill_diagonal(D, 0)
    return D

def calibrated_fill(D, FT):
    m = ~np.isnan(D) & ~np.eye(len(D), dtype=bool)
    b, a = np.polyfit(FT[m], D[m], 1)
    return np.maximum(a + b * FT, 0.0)  # internode distances cannot be negative

def write_csv(path, M, taxa):
    with open(path, "w") as f:
        f.write("," + ",".join(taxa) + "\n")
        for t, row in zip(taxa, M):
            f.write(t + "," + ",".join("NA" if np.isnan(x) else f"{x:.6g}" for x in row) + "\n")

def build_trees(D, FT, taxa, prefix):
    write_csv(prefix + ".D.csv", D, taxa)
    write_csv(prefix + ".F.csv", calibrated_fill(D, FT), taxa)
    rs = f"{HERE}/corrected_trees.R"
    if not os.path.exists(rs):
        open(rs, "w").write(R_SCRIPT)
    subprocess.run(["Rscript", rs, prefix + ".D.csv", prefix + ".F.csv", prefix], capture_output=True)
    return {k: (f"{prefix}.{k}.tre" if os.path.exists(f"{prefix}.{k}.tre") else None) for k in ("bionjs", "fillfme")}

# ---------- calibrated ASTRID-2 on a matrix (for masked matrices, which ASTRID-2 cannot read) ----------
FASTME_R = r"""
suppressMessages(library(ape))
a <- commandArgs(TRUE)
C <- as.matrix(read.csv(a[1], row.names=1, check.names=FALSE))
write.tree(fastme.bal(C, nni=TRUE, spr=(a[3] == "spr")), a[2])
"""

def upgma_star(D, taxa):
    """ASTRID-2's UPGMA on an incomplete matrix: a merged cluster's distance to k is the size-weighted mean of
    its parts' known distances, or the one that is known. A disconnected matrix merges two clusters arbitrarily."""
    n = len(taxa)
    M = np.array(D, dtype=float); np.fill_diagonal(M, np.nan)
    size, name, alive = [1] * n, list(taxa), list(range(n))
    while len(alive) > 1:
        sub = M[np.ix_(alive, alive)]
        if np.isnan(sub).all():
            i, j = alive[0], alive[1]
        else:
            x, y = np.unravel_index(np.nanargmin(sub), sub.shape)
            i, j = alive[x], alive[y]
        di, dj = M[i], M[j]
        new = np.where(np.isnan(di), dj, np.where(np.isnan(dj), di, (size[i] * di + size[j] * dj) / (size[i] + size[j])))
        M[i], M[:, i] = new, new
        M[i, i] = np.nan
        M[j], M[:, j] = np.nan, np.nan
        size[i] += size[j]; name[i] = f"({name[i]},{name[j]})"
        alive.remove(j)
    return name[alive[0]] + ";"

def internode(tree_file, taxa):
    """Internal nodes on the path between every pair of taxa (unrooted)."""
    import metrics
    return metrics.path_lengths(metrics.read_splits(tree_file, taxa), len(taxa)) - 1.0

def astrid_py(D, taxa, prefix):
    """Calibrated ASTRID-2 run on D itself: UPGMA*, then calibrated fill + FastME with NNI, then calibrated
    fill + FastME with NNI and SPR, each fill from the previous tree. Returns the final tree file."""
    rs = f"{HERE}/fastme_fill.R"
    if not os.path.exists(rs):
        open(rs, "w").write(FASTME_R)
    tree = f"{prefix}.upgma.tre"
    open(tree, "w").write(upgma_star(D, taxa) + "\n")
    for step in ("nni", "spr"):
        F = np.where(np.isnan(D), calibrated_fill(D, internode(tree, taxa)), D)
        np.fill_diagonal(F, 0)
        write_csv(f"{prefix}.{step}.csv", F, taxa)
        out = f"{prefix}.{step}.tre"
        subprocess.run(["Rscript", rs, f"{prefix}.{step}.csv", out, step], capture_output=True)
        if not os.path.exists(out):
            return None
        tree = out
    return tree

def run_one(path):
    r = json.load(open(path))
    ils, rep, cond, kind = r["ils"], r["rep"], r["cond"], r["gt"]
    sfile = grid.species_tree_file(ils, rep)
    stree = dendropy.Tree.get(data=grid.pilot.strip_species(open(sfile).read()), schema="newick")
    taxa = sorted(l.taxon.label for l in stree.leaf_node_iter())
    base = f"{HERE}/data/{ils}_{rep}/{cond}"
    work = f"{base}/corr_{kind}"; os.makedirs(work, exist_ok=True)
    G, P = gene_matrices(f"{base}/{kind}.tre", taxa)
    sc = lambda f: tb.score(sfile, f)["nRF"] if f else "FAIL"
    out = {"ils": ils, "rep": rep, "cond": cond, "gt": kind, "density": r["density"],
           "astral": r["score"]["astral"]["nRF"], "astrid2p": r["score"]["astrid2p"]["nRF"],
           "bionjs": r["score"]["bionjs"]["nRF"] if r["score"]["bionjs"] != "FAIL" else "FAIL"}
    # A: iterative pruning correction starting from fixed ASTRID-2
    T = f"{base}/{kind}.astrid2p.tre"
    for it in (1, 2, 3):
        M, B = node_branches(T, taxa)
        FT = M.sum(axis=0).reshape(len(taxa), len(taxa))
        R = restricted_distances(M, B, P)
        Gc = np.where(np.isnan(G), np.nan, G + (FT[None] - R))
        trees = build_trees(average(Gc), FT, taxa, f"{work}/A{it}")
        out[f"A{it}"] = {k: sc(f) for k, f in trees.items()}
        if trees["fillfme"] is None:
            break
        T = trees["fillfme"]
    # B and C use fixed ASTRID-2 for the fill and for C's scale factors
    T0 = f"{base}/{kind}.astrid2p.tre"
    M, B = node_branches(T0, taxa)
    FT = M.sum(axis=0).reshape(len(taxa), len(taxa))
    trees = build_trees(average(G, P.sum(axis=1).astype(float)), FT, taxa, f"{work}/B")
    out["B"] = {k: sc(f) for k, f in trees.items()}
    R = restricted_distances(M, B, P)
    off = ~np.eye(len(taxa), dtype=bool)
    scale = np.array([FT[np.ix_(p, p)][off[np.ix_(p, p)]].mean() / max(R[g][np.ix_(p, p)][off[np.ix_(p, p)]].mean(), 1e-9)
                      for g, p in enumerate(P)])
    trees = build_trees(average(G * scale[:, None, None]), FT, taxa, f"{work}/C")
    out["C"] = {k: sc(f) for k, f in trees.items()}
    # uncorrected matrix through the same two builders, for a like-for-like reference
    trees = build_trees(average(G), FT, taxa, f"{work}/U")
    out["U"] = {k: sc(f) for k, f in trees.items()}
    print(json.dumps(out), flush=True)
    return out

def main():
    paths = [p for p in sorted(glob.glob(f"{HERE}/results/grid/*.json"))
             if json.load(open(p))["rep"] <= 3 and "uniform40" not in p]
    with Pool(6) as pool:
        rows = pool.map(run_one, paths)
    json.dump(rows, open(f"{HERE}/results/corrected.json", "w"), indent=1)

if __name__ == "__main__":
    main()
