"""Task 4: small-scale statistical behaviour under the multispecies coalescent (n=8).

All 10395 unrooted topologies are scored exhaustively by
  cF   : centered linear internode objective (maximise)
  dcF  : double-centered variant (maximise)
  pF   : plain linear objective, w = d_g (maximise)
  AST  : Asteroid score sum_g sum_ij d_g(i,j) 2^-tau_{S|L_g}(i,j) (minimise)
  ASTRID: averaged matrix + exhaustive BME on full trees (minimise)
  QRT  : ASTRAL quartet score (maximise), reference
Gene distances are edge counts on the (unrooted) gene tree restricted to L_g.
"""
import sys
import itertools
import time
import numpy as np
import cache

n = 8
d = cache.load(n)
S = len(d["splits"])
pairs = list(itertools.combinations(range(n), 2))
P = len(pairs)
Tf = d["T"].astype(np.float64)                       # t_{S|L}
inL = d["inL"]
Pow = np.where(inL[None], np.exp2(-(Tf + 1)), 0)  # 2^-tau
sub_index = d["sub_index"]
FULL = (1 << n) - 1
tfull = Tf[:, sub_index[FULL], :]
powfull = np.exp2(-(tfull + 1))

# quartet topology of each species tree on each 4-subset: index of the cherry pair (0..2)
quads = list(itertools.combinations(range(n), 4))
qsplit = [((0, 1), (0, 2), (0, 3))]  # pairing patterns: a|b with first leaf


def quartet_code(tvec4, q):
    """Given restricted internode counts on quartet q, return 0/1/2 = which leaf pairs with q[0]."""
    a = q[0]
    for k, b in enumerate(q[1:]):
        p = pairs.index((min(a, b), max(a, b)))
        if tvec4[p] == 1:
            return k
    raise ValueError


Qtopo = np.zeros((S, len(quads)), dtype=np.int8)
for qi, q in enumerate(quads):
    L = sum(1 << x for x in q)
    li = sub_index[L]
    a = q[0]
    cols = [pairs.index((a, b)) for b in q[1:]]
    Qtopo[:, qi] = np.argmin(Tf[:, li, cols], axis=1)  # cherry pair has t=1, others 2


QMASK = np.array([sum(1 << x for x in q) for q in quads])
QA = np.array([[pairs.index((q[0], b)) for b in q[1:]] for q in quads])
QB = np.array([[pairs.index(tuple(sorted(set(q) - {q[0], b}))) for b in q[1:]] for q in quads])

# ------------------------------------------------------------ coalescent
def parse_species(spec):
    """spec: nested tuples (child, child, branch_length) or leaf int; returns same."""
    return spec


def sim_gene(spec, L, rng):
    """Simulate one gene tree for taxa in bitmask L (one lineage each). Returns parent dict."""
    parent = {}
    counter = [100]

    def rec(node, bl):
        if isinstance(node, int):
            lin = [node] if (L >> node & 1) else []
        else:
            lin = rec(node[0], node[2]) + rec(node[1], node[3])
        t = 0.0
        while len(lin) > 1:
            k = len(lin)
            t += rng.exponential(2.0 / (k * (k - 1)))
            if t > bl:
                break
            i, j = rng.choice(k, 2, replace=False)
            new = counter[0]; counter[0] += 1
            parent[lin[i]] = new; parent[lin[j]] = new
            lin = [x for idx, x in enumerate(lin) if idx not in (i, j)] + [new]
        return lin

    root = rec(spec, np.inf)
    assert len(root) == 1
    return parent, root[0]


def gene_dist(parent, root, taxa):
    """Edge-count distances in the unrooted gene tree (root of degree 2 suppressed)."""
    anc = {}
    for x in taxa:
        path = [x]
        while path[-1] != root:
            path.append(parent[path[-1]])
        anc[x] = path
    out = np.zeros(P)
    for p, (i, j) in enumerate(pairs):
        if i in anc and j in anc:
            si = set(anc[i])
            k = next(idx for idx, y in enumerate(anc[j]) if y in si)
            lca = anc[j][k]
            dd = k + anc[i].index(lca)
            if lca == root:
                dd -= 1
            out[p] = dd
    return out


# ------------------------------------------------------------ deletion schemes
def taxa_iid(rng, keep=0.6):
    while True:
        m = rng.random(n) < keep
        if m.sum() >= 4:
            return int(sum(1 << i for i in range(n) if m[i]))


CLADES = [0b00001111, 0b11110000]


def taxa_study(rng, g, K, backbone_frac=0.1):
    nb = max(1, int(round(backbone_frac * K)))
    if g < nb:
        return FULL
    return CLADES[rng.integers(2)]


# ------------------------------------------------------------ scoring
def score_all(genes):
    """genes: list of (Lmask, dvec). Returns dict method -> score array (higher=better)."""
    Lc = len(d["subsets"])
    Wd = np.zeros((Lc, P)); Wc = np.zeros((Lc, P)); Wdc = np.zeros((Lc, P))
    Dsum = np.zeros(P); Dcnt = np.zeros(P)
    qcount = np.zeros((len(quads), 3))
    for L, dv in genes:
        li = sub_index[L]
        m = inL[li]
        Wd[li] += dv * m
        Wc[li] += (dv - dv[m].mean()) * m
        # double centering over the gene's taxa
        taxa = [i for i in range(n) if L >> i & 1]
        Dm = np.zeros((n, n))
        for p, (i, j) in enumerate(pairs):
            Dm[i, j] = Dm[j, i] = dv[p]
        sub = Dm[np.ix_(taxa, taxa)]
        k = len(taxa)
        J = np.eye(k) - 1.0 / k
        C = J @ sub @ J
        Cf = np.zeros((n, n)); Cf[np.ix_(taxa, taxa)] = C
        Wdc[li] += np.array([Cf[i, j] for i, j in pairs]) * m
        Dsum += dv * m; Dcnt += m
        qin = (QMASK & L) == QMASK
        vals = dv[QA] + dv[QB]                        # (70,3) four-point sums
        qcount[np.flatnonzero(qin), np.argmin(vals[qin], axis=1)] += 1  # gene quartet = min sum
    out = {}
    out["cF"] = np.einsum("slp,lp->s", Tf, Wc.astype(np.float64))
    out["dcF"] = np.einsum("slp,lp->s", Tf, Wdc.astype(np.float64))
    out["pF"] = np.einsum("slp,lp->s", Tf, Wd.astype(np.float64))
    out["AST"] = -np.einsum("slp,lp->s", Pow, Wd.astype(np.float64))
    Dbar = np.where(Dcnt > 0, Dsum / np.maximum(Dcnt, 1), np.nan)
    if np.isnan(Dbar).any():
        Dbar = np.where(np.isnan(Dbar), np.nanmean(Dbar), Dbar)
    out["ASTRID"] = -(powfull @ Dbar)
    out["QRT"] = qcount[np.arange(len(quads))[None, :], Qtopo].sum(1)
    return out


def evaluate(score, true_idx):
    m = score.max()
    am = np.flatnonzero(score >= m - 1e-9 * max(1.0, abs(m)))
    hit = (1.0 / len(am)) if true_idx in am else 0.0
    rfs = np.mean([len(d["splits"][a] ^ d["splits"][true_idx]) // 2 for a in am])
    return hit, rfs


def find_index(spec):
    """Topology index of a rooted nested-tuple species tree."""
    splits = set()

    def rec(node):
        if isinstance(node, int):
            return 1 << node
        m = rec(node[0]) | rec(node[1])
        mm = FULL ^ m if m & 1 else m
        if 1 < bin(mm).count("1") < n - 1:
            splits.add(mm)
        return m
    rec(spec)
    return d["splits"].index(frozenset(splits))


def bal(x):
    return (((0, 1, x, x), (2, 3, x, x), x, x), ((4, 5, x, x), (6, 7, x, x), x, x), x, x)


def cat(x):
    t = (0, 1, x, x)
    for k in range(2, 8):
        t = (t, k, x, x)
    return t


def run(reps=30, Ks=(30, 100, 300, 1000), Klim=20000, seed=11):
    rng = np.random.default_rng(seed)
    methods = ["cF", "dcF", "pF", "AST", "ASTRID", "QRT"]
    print("cells: fraction of replicates where the true tree is the (tie-shared) argmax / mean RF of argmax")
    for tname, spec_fn, x in (("balanced", bal, 0.5), ("caterpillar", cat, 0.5),
                             ("balanced", bal, 1.0)):
        spec = spec_fn(x)
        # internal branch lengths x; pendant lengths irrelevant (one lineage per species)
        ti = find_index(spec)
        for scheme in ("complete", "iid0.6", "study"):
            t0 = time.time()
            rows = {}
            for K in list(Ks) + [Klim]:
                R = reps if K != Klim else 1
                acc = {m: [0.0, 0.0] for m in methods}
                for r in range(R):
                    genes = []
                    for g in range(K):
                        if scheme == "complete":
                            L = FULL
                        elif scheme == "iid0.6":
                            L = taxa_iid(rng)
                        else:
                            L = taxa_study(rng, g, K)
                        par, root = sim_gene(spec, L, rng)
                        genes.append((L, gene_dist(par, root, [i for i in range(n) if L >> i & 1])))
                    sc = score_all(genes)
                    for m in methods:
                        h, rf = evaluate(sc[m], ti)
                        acc[m][0] += h / R; acc[m][1] += rf / R
                rows[K] = acc
            print(f"\n## species tree {tname} (internal branches {x} CU), deletion={scheme} "
                  f"[{time.time()-t0:.0f}s]")
            print("K      " + " ".join(f"{m:>12s}" for m in methods))
            for K, acc in rows.items():
                lab = f"{K}" + ("*" if K == Klim else "")
                print(f"{lab:7s}" + " ".join(f"{acc[m][0]:5.2f}/{acc[m][1]:4.2f}  " for m in methods))
            sys.stdout.flush()
    print("\n* = single replicate with many genes, approximating the large-sample limit")


if __name__ == "__main__":
    run()
