"""H2: does per-edge quartet coverage predict edge recovery better than density alone?

For every internal edge e of the true species tree, removing e and its endpoints leaves four leaf
sets A1, A2, B1, B2. cov(e) is the fraction of quartets with one taxon from each set whose six
entries of ASTRID's matrix are observed; cov+(e) also counts quartets whose missing entries all fall
in one sum. Both are estimated from 10,000 sampled quartets. Recovery of e is recorded for several
methods, and logistic models with and without log coverage are compared by 5-fold cross-validated
deviance. Evaluation replicates (4-13), study-combination conditions only.
"""
import glob, json, os, random, sys, zlib
from multiprocessing import Pool
import numpy as np
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid, pilot

HERE = os.path.dirname(os.path.abspath(__file__))
METHODS = ["astrid2p", "astrid2cal", "bionjs", "astral"]
NSAMPLE = 10_000

def edges_with_sides(tree, idx):
    """Yield (bipartition leaf set, branch length, [A1, A2, B1, B2] as index arrays)."""
    every = set(idx.values())
    below = {}
    for nd in tree.postorder_node_iter():
        below[nd] = {idx[nd.taxon.label]} if nd.is_leaf() else set().union(*(below[c] for c in nd.child_nodes()))
    root = tree.seed_node
    for nd in tree.postorder_node_iter():
        if nd.is_leaf() or nd is root:
            continue
        kids = nd.child_nodes()
        par = nd.parent_node
        sibs = [c for c in par.child_nodes() if c is not nd]
        length = nd.edge.length or 0.0
        if par is root and len(sibs) == 2:  # trifurcating root
            sides = [below[sibs[0]], below[sibs[1]]]
        elif par is root:  # bifurcating root: the two root edges form one unrooted edge
            other = sibs[0]
            if other.is_leaf() or nd is not root.child_nodes()[0]:
                continue  # pendant edge, or the same edge already yielded from the first child
            sides = [below[c] for c in other.child_nodes()]
            length += other.edge.length or 0.0
        else:
            sib = set().union(*(below[c] for c in sibs))
            sides = [sib, every - below[par]]
        groups = [below[kids[0]], below[kids[1]]] + sides
        if any(len(g) == 0 for g in groups):
            continue
        yield below[nd], length, [np.array(sorted(g)) for g in groups]

def coverage(groups, observed, rng):
    q = np.stack([rng.choice(g, NSAMPLE) for g in groups], axis=1)
    a, b, c, d = q.T
    o = lambda x, y: observed[x, y]
    full = o(a, b) & o(c, d) & o(a, c) & o(b, d) & o(a, d) & o(b, c)
    s1, s2, s3 = o(a, b) & o(c, d), o(a, c) & o(b, d), o(a, d) & o(b, c)
    partial = (s1.astype(int) + s2 + s3) == 2  # exactly one sum has a missing entry
    return full.mean(), (full | partial).mean()

def bipartitions(path, idx):
    t = dendropy.Tree.get(path=path, schema="newick", rooting="force-unrooted", preserve_underscores=True)
    out = set()
    every = frozenset(idx.values())
    for nd in t.postorder_node_iter():
        if nd.is_leaf() or nd.parent_node is None:
            continue
        s = frozenset(idx[l.taxon.label] for l in nd.leaf_nodes())
        out.add(min(s, every - s, key=lambda x: (len(x), sorted(x))))
    return out

def run_one(path):
    r = json.load(open(path))
    ils, rep, cond, kind = r["ils"], r["rep"], r["cond"], r["gt"]
    sfile = grid.species_tree_file(ils, rep)
    st = dendropy.Tree.get(data=pilot.strip_species(open(sfile).read()), schema="newick")
    pre = f"{HERE}/data/{ils}_{rep}/{cond}/{kind}"
    m = np.load(f"{pre}.matrix.npz")
    taxa = [str(t) for t in m["taxa"]]
    idx = {t: i for i, t in enumerate(taxa)}
    observed = ~np.isnan(m["D"])
    every = frozenset(range(len(taxa)))
    est = {}
    for meth in METHODS:
        f = f"{pre}.{meth}.tre"
        est[meth] = bipartitions(f, idx) if r["score"].get(meth) not in (None, "FAIL") and os.path.exists(f) else None
    rng = np.random.default_rng(zlib.crc32(f"{ils}-{rep}-{cond}-{kind}".encode()))  # stable across processes
    rows = []
    for leafset, length, groups in edges_with_sides(st, idx):
        key = min(frozenset(leafset), every - frozenset(leafset), key=lambda x: (len(x), sorted(x)))
        cov, covp = coverage(groups, observed, rng)
        rows.append({"ils": ils, "rep": rep, "cond": cond, "gt": kind, "density": r["density"],
                     "length": length, "cov": cov, "cov_plus": covp,
                     **{f"rec_{k}": (None if v is None else int(key in v)) for k, v in est.items()}})
    return rows

def logistic(X, y, iters=50):
    beta = np.zeros(X.shape[1])
    for _ in range(iters):
        p = 1 / (1 + np.exp(-X @ beta))
        W = p * (1 - p) + 1e-9
        H = X.T @ (X * W[:, None]) + 1e-6 * np.eye(X.shape[1])
        step = np.linalg.solve(H, X.T @ (y - p))
        beta += step
        if np.abs(step).max() < 1e-8:
            break
    return beta

def cv_deviance(X, y, groups, k=5, seed=0):
    """5-fold CV deviance with folds by replicate tree, so edges of one tree stay together."""
    ug = sorted(set(groups)); random.Random(seed).shuffle(ug)
    fold = {g: i % k for i, g in enumerate(ug)}
    dev = 0.0
    for f in range(k):
        test = np.array([fold[g] == f for g in groups])
        beta = logistic(X[~test], y[~test])
        p = np.clip(1 / (1 + np.exp(-X[test] @ beta)), 1e-9, 1 - 1e-9)
        dev += -2 * np.sum(y[test] * np.log(p) + (1 - y[test]) * np.log(1 - p))
    return dev

def main():
    paths = [p for p in sorted(glob.glob(f"{HERE}/results/grid/*.json"))
             if json.load(open(p))["rep"] >= 4 and os.path.basename(p).split("_")[2].startswith("c")]
    with Pool(8) as pool:
        rows = [row for rs in pool.map(run_one, paths) for row in rs]
    json.dump(rows, open(f"{HERE}/results/coverage_edges.json", "w"))
    lines = [f"# H2: coverage vs density ({len(rows)} edges from {len(paths)} datasets)\n",
             "| Method | Edges | Recovered | CV deviance: base | + log cov | + log cov+ | Coef log cov (full fit) |",
             "|---|---|---|---|---|---|---|"]
    for meth in METHODS:
        R = [x for x in rows if x[f"rec_{meth}"] is not None]
        y = np.array([x[f"rec_{meth}"] for x in R], dtype=float)
        base = np.column_stack([np.ones(len(R)), [x["density"] for x in R], [x["ils"] == "high" for x in R],
                                [x["gt"] == "est" for x in R], np.log([max(x["length"], 1.0) for x in R])]).astype(float)
        lc = np.log(np.array([x["cov"] for x in R]) + 1e-3)
        lcp = np.log(np.array([x["cov_plus"] for x in R]) + 1e-3)
        mu, sd = base[:, 1:].mean(0), base[:, 1:].std(0) + 1e-12
        base[:, 1:] = (base[:, 1:] - mu) / sd
        z = lambda v: (v - v.mean()) / (v.std() + 1e-12)
        groups = [(x["ils"], x["rep"], x["cond"], x["gt"]) for x in R]
        d0 = cv_deviance(base, y, groups)
        d1 = cv_deviance(np.column_stack([base, z(lc)]), y, groups)
        d2 = cv_deviance(np.column_stack([base, z(lcp)]), y, groups)
        coef = logistic(np.column_stack([base, z(lc)]), y)[-1]
        lines.append(f"| {meth} | {len(R)} | {y.mean():.3f} | {d0:.1f} | {d1:.1f} | {d2:.1f} | {coef:+.3f} |")
    # recovery by coverage bin, pooled over methods that never fail
    lines.append("\n| cov bin | Edges | Recovered (fixed ASTRID-2) | Recovered (calibrated) | Recovered (ASTRAL) |")
    lines.append("|---|---|---|---|---|")
    bins = [0, 1e-9, 0.01, 0.05, 0.2, 0.5, 1.01]
    for lo, hi in zip(bins[:-1], bins[1:]):
        B = [x for x in rows if lo <= x["cov"] < hi]
        if B:
            f = lambda m: np.mean([x[f"rec_{m}"] for x in B if x[f"rec_{m}"] is not None])
            lines.append(f"| [{lo:g}, {hi:g}) | {len(B)} | {f('astrid2p'):.3f} | {f('astrid2cal'):.3f} | {f('astral'):.3f} |")
    open(f"{HERE}/results/h2_summary.md", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))

if __name__ == "__main__":
    main()
