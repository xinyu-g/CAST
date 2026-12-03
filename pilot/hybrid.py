"""Hybrid method: complete ASTRID's matrix from the fixed ASTRID-2 tree, then amalgamate quartets with wQMC.

Missing entries are filled with internode distances (internal nodes on the path) in the fixed
ASTRID-2 tree, as ASTRID-2's own fill-in does. Quartets whose six entries are all observed keep
weight gap * (fewest gene trees behind an entry); quartets that use any filled entry get
alpha * gap * (fewest gene trees behind an observed entry, or 1 if none is observed).
"""
import os, sys
import numpy as np
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qmethod as qm

def tree_internode_matrix(tree_file, taxa):
    t = dendropy.Tree.get(path=tree_file, schema="newick", rooting="force-unrooted",
                          preserve_underscores=True)
    t.collapse_basal_bifurcation()
    for e in t.postorder_edge_iter():
        e.length = 1.0
    pdm = t.phylogenetic_distance_matrix()
    lab = {x.taxon.label: x.taxon for x in t.leaf_node_iter()}
    n = len(taxa)
    M = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            M[i, j] = M[j, i] = pdm.distance(lab[taxa[i]], lab[taxa[j]]) - 1
    return M

def calibrate(D, F):
    """Map tree distances onto the scale of observed entries by least squares (D ~ a + b F)."""
    m = ~np.isnan(D) & ~np.eye(len(D), dtype=bool)
    b, a = np.polyfit(F[m], D[m], 1)
    return a + b * F, (a, b)

def hybrid_quartets(D, N, fill, alpha):
    """Return (Q, topo, w) on the matrix completed with `fill` at the missing entries."""
    observed = ~np.isnan(D)
    C = np.where(observed, D, fill)
    Q = qm.all_quartets(len(D))
    a, b, c, d = Q.T
    S = np.stack([C[a, b] + C[c, d], C[a, c] + C[b, d], C[a, d] + C[b, c]], axis=1)
    pairs = [(a, b), (c, d), (a, c), (b, d), (a, d), (b, c)]
    obs = np.stack([observed[x, y] for x, y in pairs], axis=1)
    cnt = np.stack([np.where(observed[x, y], N[x, y], np.inf) for x, y in pairs], axis=1).min(axis=1)
    cnt = np.where(np.isinf(cnt), 1.0, cnt)
    Ss = np.sort(S, axis=1)
    topo = np.argmin(S, axis=1)
    w = (Ss[:, 1] - Ss[:, 0]) * cnt * np.where(obs.all(axis=1), 1.0, alpha)
    keep = w > 0
    return Q[keep], topo[keep], w[keep]

def prior_quartets(D, N, F, alpha):
    """Fully observed quartets from the data; every other quartet takes its topology from the tree
    behind F (internode distances of the fixed ASTRID-2 tree), weighted alpha * median observed weight."""
    Q = qm.all_quartets(len(D))
    a, b, c, d = Q.T
    S = np.stack([D[a, b] + D[c, d], D[a, c] + D[b, d], D[a, d] + D[b, c]], axis=1)
    full = ~np.isnan(S).any(axis=1)
    Nm = np.stack([N[a, b], N[c, d], N[a, c], N[b, d], N[a, d], N[b, c]], axis=1).min(axis=1)
    Ss = np.sort(S[full], axis=1)
    w_obs = (Ss[:, 1] - Ss[:, 0]) * Nm[full]
    T = np.stack([F[a, b] + F[c, d], F[a, c] + F[b, d], F[a, d] + F[b, c]], axis=1)[~full]
    Ts = np.sort(T, axis=1)
    resolved = Ts[:, 1] > Ts[:, 0]  # the tree resolves the quartet (it is binary, so nearly always)
    topo = np.concatenate([np.argmin(S[full], axis=1), np.argmin(T, axis=1)[resolved]])
    w = np.concatenate([w_obs, np.full(int(resolved.sum()), alpha * np.median(w_obs[w_obs > 0]))])
    Qo = np.concatenate([Q[full], Q[~full][resolved]])
    keep = w > 0
    return Qo[keep], topo[keep], w[keep]
