"""Core utilities for the linear internode objective study.

Unrooted binary trees on leaves 0..n-1 are stored as edge lists; internal
nodes have ids >= n.  Pairs (i<j) are indexed in lexicographic order.
"""
import itertools
import numpy as np


def pair_index(n):
    pairs = list(itertools.combinations(range(n), 2))
    return pairs, {p: k for k, p in enumerate(pairs)}


# ---------------------------------------------------------------- enumeration
def enumerate_unrooted(n):
    """All unrooted binary topologies on n>=3 leaves (stepwise addition)."""
    start = [(0, n), (1, n), (2, n)]
    trees = [start]
    nxt_internal = n + 1
    for k in range(3, n):
        new = []
        for edges in trees:
            w = n + (k - 2)  # internal id for this insertion (same across trees)
            for e_idx, (u, v) in enumerate(edges):
                ed = edges[:e_idx] + edges[e_idx + 1:] + [(u, w), (w, v), (k, w)]
                new.append(ed)
        trees = new
    return trees


def adjacency(edges):
    adj = {}
    for u, v in edges:
        adj.setdefault(u, []).append(v)
        adj.setdefault(v, []).append(u)
    return adj


def side_mask(adj, n, frm, to):
    """Leaf bitmask of the component containing `to` after removing edge frm-to."""
    mask = 0
    stack = [(to, frm)]
    while stack:
        x, par = stack.pop()
        if x < n:
            mask |= 1 << x
        for y in adj[x]:
            if y != par:
                stack.append((y, x))
    return mask


class TreeInfo:
    """Precomputed per-topology data used by the per-node (tripartition) formula."""

    def __init__(self, edges, n):
        self.edges = edges
        self.n = n
        adj = adjacency(edges)
        self.internal = sorted(v for v in adj if v >= n)
        pairs, _ = pair_index(n)
        P = len(pairs)
        # tripartition masks per internal node
        self.trip = []
        M = np.zeros((len(self.internal), P), dtype=np.int64)  # third-subtree mask, 0 if not on path
        for a, v in enumerate(self.internal):
            masks = [side_mask(adj, n, v, u) for u in adj[v]]
            self.trip.append(tuple(masks))
            for p, (i, j) in enumerate(pairs):
                bi = [b for b in range(3) if masks[b] >> i & 1][0]
                bj = [b for b in range(3) if masks[b] >> j & 1][0]
                if bi != bj:
                    M[a, p] = masks[3 - bi - bj]
        self.M = M
        full = (1 << n) - 1
        self.t_full = (M != 0).sum(0)
        # nontrivial splits, normalised to the side not containing leaf 0
        sp = set()
        for u, v in edges:
            if u >= n and v >= n:
                m = side_mask(adj, n, u, v)
                if m & 1:
                    m = full ^ m
                sp.add(m)
        self.splits = frozenset(sp)

    def t_restricted_formula(self, L):
        """t_{S|L}(i,j) for all pairs via the per-node formula (0 for pairs not in L)."""
        pairs, _ = pair_index(self.n)
        inL = np.array([(L >> i & 1) and (L >> j & 1) for i, j in pairs], dtype=bool)
        t = ((self.M & L) != 0).sum(0)
        return np.where(inL, t, 0)


# ------------------------------------------------- direct (independent) method
def restrict_direct(edges, n, L):
    """Explicitly build S|L: prune leaves not in L, drop dangling internal nodes,
    suppress degree-2 nodes.  Returns adjacency dict (sets)."""
    adj = {}
    for u, v in edges:
        adj.setdefault(u, set()).add(v)
        adj.setdefault(v, set()).add(u)
    changed = True
    while changed:
        changed = False
        for x in list(adj):
            if len(adj[x]) <= 1 and not (x < n and (L >> x & 1)):
                for y in adj[x]:
                    adj[y].discard(x)
                del adj[x]
                changed = True
    changed = True
    while changed:
        changed = False
        for x in list(adj):
            if x >= n and len(adj[x]) == 2:
                a, b = adj[x]
                adj[a].discard(x); adj[b].discard(x)
                adj[a].add(b); adj[b].add(a)
                del adj[x]
                changed = True
    return adj


def internode_counts_direct(adj, n, leaves):
    """Internal-node count on each leaf-leaf path (BFS)."""
    out = {}
    for i in leaves:
        dist = {i: 0}
        q = [i]
        while q:
            x = q.pop(0)
            for y in adj[x]:
                if y not in dist:
                    dist[y] = dist[x] + 1
                    q.append(y)
        for j in leaves:
            if j > i:
                out[(i, j)] = dist[j] - 1  # edges - 1 = internal nodes
    return out


# ------------------------------------------------------------- shapes, RF
def rooted_canon(adj, x, par):
    ch = [rooted_canon(adj, y, x) for y in adj[x] if y != par]
    if not ch:
        return "L"
    return "(" + ",".join(sorted(ch)) + ")"


def shape_key(edges):
    """Canonical unlabeled shape: min over rootings at internal nodes."""
    adj = adjacency(edges)
    return min(rooted_canon(adj, v, None) for v in adj if len(adj[v]) > 1)


def rf(splits_a, splits_b):
    return len(splits_a ^ splits_b) // 2


# ------------------------------------------------------- full tensor for n
def build_tensor(n, subsets):
    """T[s, l, p] = t_{S_s|L_l}(pair p) (int8), plus TreeInfo list."""
    trees = enumerate_unrooted(n)
    infos = [TreeInfo(e, n) for e in trees]
    pairs, _ = pair_index(n)
    subsets = np.asarray(subsets, dtype=np.int64)
    inL = np.array([[(L >> i & 1) and (L >> j & 1) for i, j in pairs] for L in subsets], dtype=bool)
    M = np.stack([ti.M for ti in infos])  # (S, V, P)
    T = np.zeros((len(infos), len(subsets), len(pairs)), dtype=np.int8)
    for l, L in enumerate(subsets):
        T[:, l, :] = ((M & L) != 0).sum(1) * inL[l]
    return infos, T, inL
