"""Task 2: check t_{S|L}(i,j) = sum_v [v on i-j path in S][third subtree of v meets L]
and F(S) = sum over internal nodes of a tripartition-only term."""
import random
import numpy as np
from trees import TreeInfo, restrict_direct, internode_counts_direct, pair_index


def random_tree(n, rng):
    edges = [(0, n), (1, n), (2, n)]
    for k in range(3, n):
        w = n + k - 2
        e = rng.randrange(len(edges))
        u, v = edges.pop(e)
        edges += [(u, w), (w, v), (k, w)]
    return edges


def node_term(trip, L, W):
    """Per-node term: depends only on the tripartition (A,B,C), the gene's taxon set L
    and the gene's weights W (dict pair->w)."""
    tot = 0.0
    A, B, C = trip
    for X, Y, Z in ((A, B, C), (A, C, B), (B, C, A)):
        if Z & L == 0:
            continue
        for (i, j), w in W.items():
            if ((X >> i & 1) and (Y >> j & 1)) or ((X >> j & 1) and (Y >> i & 1)):
                tot += w
    return tot


def main():
    rng = random.Random(1)
    n_checks = n_pair_checks = n_F = 0
    max_err = 0.0
    for trial in range(3000):
        n = rng.randint(4, 12)
        edges = random_tree(n, rng)
        ti = TreeInfo(edges, n)
        pairs, _ = pair_index(n)
        # several genes with random taxon sets (>=3 taxa) and random weights
        genes = []
        for g in range(rng.randint(1, 5)):
            k = rng.randint(3, n)
            Ls = rng.sample(range(n), k)
            L = sum(1 << x for x in Ls)
            W = {(i, j): rng.gauss(0, 1) for i, j in pairs if (L >> i & 1) and (L >> j & 1)}
            genes.append((L, sorted(Ls), W))
        F_direct = 0.0
        for L, Ls, W in genes:
            adj = restrict_direct(edges, n, L)
            tdir = internode_counts_direct(adj, n, Ls)
            tfor = ti.t_restricted_formula(L)
            for p, (i, j) in enumerate(pairs):
                if (i, j) in tdir:
                    n_pair_checks += 1
                    assert tdir[(i, j)] == tfor[p], (edges, L, i, j, tdir[(i, j)], tfor[p])
            F_direct += sum(W[pq] * tdir[pq] for pq in W)
            n_checks += 1
        F_nodes = sum(node_term(trip, L, W) for trip in ti.trip for L, Ls, W in genes)
        max_err = max(max_err, abs(F_direct - F_nodes))
        n_F += 1
    print(f"restricted-tree checks: {n_checks} gene/tree combos, {n_pair_checks} pairs, all equal")
    print(f"F direct vs per-node sum: {n_F} trees, max |diff| = {max_err:.2e}")


if __name__ == "__main__":
    main()
