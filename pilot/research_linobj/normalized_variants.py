"""Explore per-node normalisations that keep tripartition decomposability.
Noise-free test: one gene = G on all n taxa, one representative G per shape.
Node term at v with tripartition (A,B,C):
  lin   : sum_{(X,Y)} sum_{X x Y} w            (= the linear internode objective)
  mean  : sum_{(X,Y)} mean_{X x Y} w           (cross-pair mean per side pair)
  sqrt  : sum_{(X,Y)} sum_{X x Y} w / sqrt(|X||Y|)
with w = centred internode distance of G.  Pass = G is the unique maximiser."""
import itertools
import numpy as np
from trees import enumerate_unrooted, TreeInfo, shape_key


def run(n):
    trees = enumerate_unrooted(n)
    infos = [TreeInfo(e, n) for e in trees]
    pairs = list(itertools.combinations(range(n), 2))
    P = len(pairs)
    V = n - 2
    I = np.zeros((len(infos), V, 3, P))
    sz = np.zeros((len(infos), V, 3))
    for s, ti in enumerate(infos):
        for v, (A, B, C) in enumerate(ti.trip):
            for k, (X, Y) in enumerate(((A, B), (A, C), (B, C))):
                for p, (i, j) in enumerate(pairs):
                    if ((X >> i & 1) and (Y >> j & 1)) or ((X >> j & 1) and (Y >> i & 1)):
                        I[s, v, k, p] = 1
                sz[s, v, k] = bin(X).count("1") * bin(Y).count("1")
    reps = {}
    for s, ti in enumerate(infos):
        reps.setdefault(shape_key(ti.edges), s)
    for name, norm in (("lin", np.ones_like(sz)), ("mean", sz), ("sqrt", np.sqrt(sz))):
        res = []
        for key, g in reps.items():
            w = infos[g].t_full - infos[g].t_full.mean()
            sc = ((I @ w) / norm).sum((1, 2))
            am = np.flatnonzero(sc >= sc.max() - 1e-9)
            res.append(am.tolist() == [g])
        print(f"n={n} {name:5s}: true tree unique maximiser for {sum(res)}/{len(res)} shapes")


if __name__ == "__main__":
    for n in (6, 7, 8):
        run(n)
