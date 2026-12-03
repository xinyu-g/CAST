"""Task 3: shape bias of plain vs centered linear internode objective.

A. Noise-free input (genes = species tree, or its restrictions): is the true tree the
   unique maximiser?  (A necessary condition for consistency.)
B. No-signal input (uniform random gene trees / star gene trees): which shapes win?
"""
import collections
import numpy as np
import cache

rng = np.random.default_rng(7)


def shape_labels(d):
    keys = sorted(set(d["shapes"]), key=lambda s: -d["shapes"].count(s))
    t = d["t_full"]
    out = {}
    for k in keys:
        idx = d["shapes"].index(k)
        # label: sum of internode counts over pairs (Wiener-type index) / #labelled topologies
        out[k] = f"W{int(t[idx].sum())}/N{d['shapes'].count(k)}"
    return out


def argmax_set(x, tol=1e-9):
    m = x.max()
    return np.flatnonzero(x >= m - tol)


def centered(W, inL):
    """Subtract each gene/subset's mean over its own pairs."""
    cnt = inL.sum(1, keepdims=True)
    mu = (W * inL).sum(1, keepdims=True) / np.maximum(cnt, 1)
    return (W - mu) * inL


def part_A(n):
    d = cache.load(n)
    T = d["T"].astype(np.float64)
    inL = d["inL"]
    full = d["sub_index"][(1 << n) - 1]
    tS = T[:, full, :]  # (S,P)
    reps = {}
    for s, k in enumerate(d["shapes"]):
        reps.setdefault(k, s)
    lab = shape_labels(d)
    print(f"\n=== n={n}: noise-free input, one representative true tree per shape ===")
    for k, s in reps.items():
        res = []
        # (1) complete data, D = internode counts of T
        w = tS[s] - tS[s].mean()
        Fc = tS @ w
        Fp = tS @ tS[s]
        for name, F in (("centered", Fc), ("plain", Fp)):
            am = argmax_set(F)
            res.append(f"{name}: true-is-argmax={s in am} |argmax|={len(am)} "
                       f"best-shape={lab[d['shapes'][am[0]]]} RF={len(d['splits'][am[0]] ^ d['splits'][s])//2}")
        # (2) complete data, tree metric with random edge lengths on T (20 draws)
        ok = 0
        for rep in range(20):
            D = random_tree_metric(d, s, n)
            F = tS @ (D - D.mean())
            ok += int(argmax_set(F).tolist() == [s])
        res.append(f"centered w/ random edge lengths: unique-argmax-is-true {ok}/20")
        # (3) missing data, genes = T|L for every L with |L|=k (noise free), centered per gene
        for kk in range(4, n):
            sel = np.array([bin(L).count("1") == kk for L in d["subsets"]])
            W = centered(T[s][sel], inL[sel])
            F = np.einsum("slp,lp->s", T[:, sel, :], W)
            am = argmax_set(F)
            res.append(f"genes=T|L all |L|={kk}: true-is-unique-argmax={am.tolist()==[s]}")
        print(f"true shape {lab[k]} ({k}):")
        for r in res:
            print("   ", r)


def random_tree_metric(d, s, n):
    """Path lengths on topology s with Exp(1)+0.05 edge lengths (pendant and internal)."""
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    pend = rng.exponential(1.0, n) + 0.05
    D = np.array([pend[i] + pend[j] for i, j in pairs])
    for m in d["splits"][s]:
        l = rng.exponential(1.0) + 0.05
        D += l * np.array([((m >> i) & 1) != ((m >> j) & 1) for i, j in pairs])
    return D


def part_B(n, K_list=(10, 100, 1000), reps=200, keep=None):
    d = cache.load(n)
    T = d["T"].astype(np.float64)
    inL = d["inL"]
    S, Lc, P = T.shape
    lab = shape_labels(d)
    shapes = np.array([lab[k] for k in d["shapes"]])
    base = collections.Counter(shapes)
    full = d["sub_index"][(1 << n) - 1]
    print(f"\n=== n={n}: no-signal genes (uniform random topologies), keep={keep} ===")
    print("base rate of shapes:", {k: round(v / S, 3) for k, v in base.items()})
    for K in K_list:
        win = {"centered": collections.Counter(), "plain": collections.Counter()}
        for r in range(reps):
            G = rng.integers(0, S, K)
            if keep is None:
                ls = np.full(K, full)
            else:
                ls = []
                while len(ls) < K:
                    m = rng.random(n) < keep
                    if m.sum() >= 4:
                        ls.append(d["sub_index"][int(sum(1 << i for i in range(n) if m[i]))])
                ls = np.array(ls)
            Wd = np.zeros((Lc, P))
            Wc = np.zeros((Lc, P))
            dg = (T[G, ls, :] + 1) * inL[ls]          # edge-count distances of gene trees
            np.add.at(Wd, ls, dg)
            np.add.at(Wc, ls, centered(dg, inL[ls]))
            for name, W in (("centered", Wc), ("plain", Wd)):
                F = np.einsum("slp,lp->s", T, W)
                am = argmax_set(F)
                for a in am:
                    win[name][shapes[a]] += 1.0 / len(am) / reps
        for name in win:
            print(f"K={K:5d} {name:8s} argmax shape freq:",
                  {k: round(win[name][k], 3) for k in base})
    # star genes: d constant
    tsum = d["t_full"].sum(1)
    print("star genes (all gene distances equal): centered F == 0 for every tree; plain F = c*sum t_S,"
          f" maximised by shape {shapes[np.argmax(tsum)]} (sum t ranges {tsum.min()}..{tsum.max()})")


if __name__ == "__main__":
    for n in (6, 7, 8):
        part_A(n)
    part_B(6)
    part_B(8, reps=100)
    part_B(8, reps=100, keep=0.6)
