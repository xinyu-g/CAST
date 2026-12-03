"""For a single noise-free gene on its full taxon set (n=4..8): is S=G the unique maximiser
of centered F_G(S) = sum_ij (t_G - mean t_G) t_S ?  Prints a concrete counterexample."""
import numpy as np
import cache
from trees import adjacency


def newick(edges, n):
    adj = adjacency(edges)
    names = "abcdefghijkl"

    def rec(x, par):
        if x < n:
            return names[x]
        return "(" + ",".join(rec(y, x) for y in adj[x] if y != par) + ")"
    root = n  # an internal node
    return "(" + ",".join(rec(y, root) for y in adj[root]) + ");"


for n in range(5, 9):
    d = cache.load(n)
    full = d["sub_index"][(1 << n) - 1]
    t = d["T"][:, full, :].astype(float)
    W = t - t.mean(1, keepdims=True)
    F = t @ W.T                         # F[s, g]
    diag = np.diag(F)
    best = F.max(0)
    uniq = [(F[:, g] >= best[g] - 1e-9).sum() == 1 and diag[g] >= best[g] - 1e-9 for g in range(len(t))]
    ok = [diag[g] >= best[g] - 1e-9 for g in range(len(t))]
    print(f"n={n}: G is a maximiser for {np.mean(ok):.3f} of G, unique maximiser for {np.mean(uniq):.3f}")
    if not all(ok):
        g = int(np.flatnonzero(~np.array(ok))[0])
        s = int(np.argmax(F[:, g]))
        print("   counterexample G =", newick(d["edges"][g], n), f"F_G(G)={diag[g]:.3f}",
              f"sum t_G={t[g].sum():.0f}")
        print("   better       S =", newick(d["edges"][s], n), f"F_G(S)={F[s, g]:.3f}",
              f"sum t_S={t[s].sum():.0f}",
              "RF =", len(d["splits"][s] ^ d["splits"][g]) // 2)
        # same with double centering
        k = n
        J = np.eye(k) - 1.0 / k
        import itertools
        pairs = list(itertools.combinations(range(n), 2))
        Dm = np.zeros((n, n))
        for p, (i, j) in enumerate(pairs):
            Dm[i, j] = Dm[j, i] = t[g, p]
        C = J @ Dm @ J
        w2 = np.array([C[i, j] for i, j in pairs])
        F2 = t @ w2
        print(f"   double-centred: F(G)={F2[g]:.3f}, max={F2.max():.3f}, G is maximiser={F2[g] >= F2.max() - 1e-9}")
