"""Tree comparison for the full experiments: normalized RF, normalized quartet distance, and recovery of
within-group and between-group edges of the true tree.

Trees are compared through their nontrivial splits, each stored as the side that does not contain taxa[0].
Path lengths in edges follow from the splits, and a quartet's topology is the pairing with the smallest
four-point sum (unresolved when all three sums tie), so polytomies and a basal bifurcation are handled.
"""
import functools, itertools, os
import numpy as np
import dendropy

def read_splits(tree, taxa):
    """Nontrivial splits of a newick file (or dendropy tree) as frozensets of taxon indices."""
    if isinstance(tree, str):
        tree = dendropy.Tree.get(path=tree, schema="newick", rooting="force-unrooted", preserve_underscores=True)
    idx = {t: i for i, t in enumerate(taxa)}
    n, below, out = len(taxa), {}, set()
    for nd in tree.postorder_node_iter():
        below[nd] = frozenset([idx[nd.taxon.label]]) if nd.is_leaf() else frozenset().union(*(below[c] for c in nd.child_nodes()))
        side = below[nd] if 0 not in below[nd] else frozenset(range(n)) - below[nd]
        if 2 <= len(side) <= n - 2:
            out.add(side)
    return out

def path_lengths(splits, n):
    """Edges between every pair of taxa: the nontrivial splits separating them plus the two leaf edges."""
    S = np.zeros((len(splits), n), dtype=np.int32)
    for k, s in enumerate(splits):
        S[k, list(s)] = 1
    P = S.T @ (1 - S) + (1 - S).T @ S + 2
    np.fill_diagonal(P, 0)
    return P

@functools.lru_cache(maxsize=None)
def _triples(m):
    return np.array(list(itertools.combinations(range(m), 3)), dtype=np.int32).reshape(-1, 3)

def _topologies(P, a):
    """Topology code of every quartet (a, b, c, d) with a < b < c < d: 0 = ab|cd, 1 = ac|bd, 2 = ad|bc, 3 = unresolved."""
    t = _triples(len(P) - a - 1) + a + 1
    b, c, d = t[:, 0], t[:, 1], t[:, 2]
    s = np.stack([P[a, b] + P[c, d], P[a, c] + P[b, d], P[a, d] + P[b, c]], axis=1)
    code = s.argmin(axis=1)
    return np.where((s == s.min(axis=1, keepdims=True)).sum(axis=1) > 1, 3, code)

def quartet_distance(sa, sb, n):
    """Fraction of quartets whose topologies differ (a resolved vs an unresolved quartet counts as different)."""
    Pa, Pb = path_lengths(sa, n), path_lengths(sb, n)
    diff = sum(int((_topologies(Pa, a) != _topologies(Pb, a)).sum()) for a in range(n - 3))
    return diff / (n * (n - 1) * (n - 2) * (n - 3) // 24)

def edge_types(true_splits, groups, taxa):
    """Split each true split into within-group (one side is a proper subset of a group) and between-group."""
    idx = {t: i for i, t in enumerate(taxa)}
    G = [frozenset(idx[t] for t in g) for g in groups]
    full = frozenset(range(len(taxa)))
    within = {s for s in true_splits if any(side < g for g in G for side in (s, full - s))}
    return within, true_splits - within

def ok(f):
    return bool(f) and os.path.exists(f) and os.path.getsize(f) > 0

def score(est, true, taxa, groups=None):
    """nRF and nQD of est against true; with groups, also [recovered, total] within and between groups."""
    if not ok(est):
        return "FAIL"
    n = len(taxa)
    se, st = read_splits(est, taxa), read_splits(true, taxa)
    out = {"nRF": round((len(st - se) + len(se - st)) / (2 * (n - 3)), 3),
           "nQD": round(quartet_distance(se, st, n), 4)}
    if groups:
        within, between = edge_types(st, groups, taxa)
        out["within"] = [len(within & se), len(within)]
        out["between"] = [len(between & se), len(between)]
    return out

def fn_fp(est, true, taxa):
    """nRF, nFN and nFP of est against true (internal splits only). nFN = true splits missing from est over the true
    tree's internal splits; nFP = est splits not in true over est's internal splits. They equal nRF when both
    trees are binary."""
    if not ok(est):
        return "FAIL"
    n = len(taxa)
    se, st = read_splits(est, taxa), read_splits(true, taxa)
    return {"nRF": round((len(st - se) + len(se - st)) / (2 * (n - 3)), 4),
            "nFN": round(len(st - se) / max(len(st), 1), 4), "nFP": round(len(se - st) / max(len(se), 1), 4),
            "resolved": round(len(se) / (n - 3), 4)}
