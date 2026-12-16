"""New CAST (2026-12-13): PGc1 of screen_PG_cal as a standalone, single-threaded pipeline with exact CPU levers.

Method (PGc1; unchanged from screen_PG_cal)
  Stage 1 is cast.py's: D = mean internode count over the gene trees containing both taxa (written to <prefix>.D.csv),
  the Cal fill (UPGMA* + one-round calibration) and, if D has a NaN, the SP fill (Floyd-Warshall), FastME (balanced ME,
  NNI + SPR) on each fill. The switch g = 1 if w_mean >= 0.03 (w = fast_weights.char_weights_fast, seed = dataset name).
  g = 0  stock Asteroid from the Cal start and from the SP start (cast.py's two stage-2 runs); the result with the higher
         printed score wins, a tie goes to Cal (cast.py's rule). The output equals cast.py's.
  g = 1  pseudo-gene M = u_F Fcal + u_H H (u_F = 0.2 |A_SP|/B_SP, u_H = 0.5 kappa* |A_SP|/PA_SP, kappa* = 1.394), with
         Fcal the Cal fill of D read back from <prefix>.D.csv and the normalisers from the SP start (r0; the Cal start
         on a complete matrix). Patched Asteroid (bin/asteroid_v1.0_pg --extra-matrix M) from the Cal start and from
         r0 (one run if they are the same file); both ends rescored in one call by the patched scorer with M; the higher
         17-digit score wins, a tie goes to Cal.

Exact levers (each gives the same bytes as the original; checked on the 1040 simulated sets and on the 16 real sets)
  1 one dendropy parse of each gene line. The parse gives the taxa (cast.py's sorted label set, underscores read as
    cast.py reads them), the weights' (L, splits) pairs (detect2.gene_splits, same set construction) and the gene
    matrices: internode counts from the splits with BLAS path counts (S^T (1 - S) is a sum of 0/1 products, an exact
    integer in float64), accumulated into D in float64 (integer sums, exact in any order; the division is average()'s).
    Gene trees where splits and dendropy's phylogenetic_distance_matrix can disagree (a degree-2 node that
    collapse_basal_bifurcation keeps: an internal node with one child, or a two-child root with no child of degree >= 2,
    e.g. a two-leaf gene) are recomputed with corrected.gene_matrices' own per-tree code. No FastScore, no second parse.
    --npz-cache reads/writes <genes>.genes.npz exactly as corrected.gene_matrices does (G float32, P bool).
  2 stock searches with a native arm64 build instead of x86 asteroid_v1.0_start under Rosetta: by default
    bin/asteroid_lowmem_pg (also used for the g = 1 searches), with --backend classic bin/asteroid_v1.0_multistart. Empirical (FMA can change floating point), checked against the stored CAST runs. --x86-stock restores the
    x86 binary.
  4 g = 1 runs no stock search.
  5 both FastME fills in one Rscript session (the same ape call, fastme.bal(C, nni=TRUE, spr=TRUE), per fill; a fill
    whose FastME fails gives no tree, as a separate call would).
  6 g = 0 runs no rescore: cast.py's printed-score rule.
  7 |A_SP| from the C++ stock scorer (bin/prec.asteroid_score_arm64 --score-only on the SP start without branch
    lengths), as screen_PG_cal.matrix_time and screen_PG_T2.setup2 (n > 300) do, instead of FastScore. --fastscore
    restores FastScore (imports constrained_search, hence scipy).
  8 lean imports: numpy, dendropy, metrics, fast_cal (its module level imports only the standard library and numpy)
    and fast_weights. No screen_* module, scipy, exact_L, corrected, tree_free or cast.
  Also from fast_cal (verified bit-identical there): upgma_star, internode, utree_dist.
Copied verbatim (to avoid their modules' heavy imports): corrected.write_csv / average / calibrated_fill,
  cast.sp_fill, tree_free.read_csv, screen_PG_T0.write_matrix / strip_bl, gated2.fitch_vec, the UTree constructor of
  terrace_select (as _UTree), corrected.gene_matrices' per-tree loop (as _gene_row_dendropy), detect2.gene_splits'
  set construction (in gene_splits_all), screen_PG_T2.matrix, screen_PG_T0g.KAPPA.

Single-threaded: BLAS threads and ASTEROID_THREADS default to 1 (environment variables set before numpy loads).

  python new_cast.py <gene trees> <output prefix> [--seed NAME] [--studies FILE] [--x86-stock] [--fastscore]
                     [--npz-cache] [--profile] [--h-blas-threads N] [--backend lowmem|classic]
  --backend  lowmem (default): every search (stock and pseudo-gene) with bin/asteroid_lowmem_pg (compact/lazy build,
           byte-identical to asteroid_v1.0_multistart without a matrix and to asteroid_v1.0_pg with one, per the
           lowmem_pg check and verify_new_cast.py); classic: asteroid_v1.0_multistart (stock) and asteroid_v1.0_pg (g = 1).
           --x86-stock overrides the stock binary with cast.py's x86 asteroid_v1.0_start.
  --seed   seed of the weights (default: basename of the gene file's directory, as the screens use)
  --h-blas-threads N   compute H (g = 1 only) with N OpenBLAS threads. H's last bits depend on the BLAS thread count;
           the stored screen_PG_cal / run_PG_real runs used the default of 10 threads on the laptop, so N = 10
           reproduces them there. Default: the process setting (1).
Writes cast.py's files (<prefix>.D.csv, .cal.upgma.tre, .{cal,sp}.{csv,tre}, .cast.tre, .cast.json, with
--studies also cast.py's refinement files) and, by branch:
  g = 0  <prefix>.cast_{cal,sp}.*  (stock Asteroid, as cast.py)
  g = 1  <prefix>.pg.cal.upgma.tre (Fcal's UPGMA*), <prefix>.sp_nobl.nwk, <prefix>.sp_score.exactScores.txt (|A_SP|),
         <prefix>.M.csv, <prefix>.pg_{cal,r0}.* (patched Asteroid), <prefix>.pgc1_cands.nwk,
         <prefix>.pgc1_rescore.exactScores.txt
<prefix>.cast.json: {"score", "pick", "g", "w_mean", "method": "PGc1", "binary"} (+ "norm" where g = 1, "refine").
--profile adds <prefix>.profile.json (CPU per stage, self and children). Prints the path of the final tree.
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS",
           "ASTEROID_THREADS"):
    os.environ.setdefault(_v, "1")
for _v in ("ASTEROID_LAZY", "ASTEROID_PRUNE_BATCH"):    # asteroid_lowmem_pg: leave its tuning variables unset
    os.environ.pop(_v, None)
import json, re, resource, shutil, subprocess, time
import numpy as np
import dendropy

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import fast_cal as FC          # module level: json, os, shutil, sys, time, numpy only
import metrics                 # dendropy + numpy (read_splits for the UPGMA* internode counts)

BIN = f"{HERE}/bin"
STOCK_NATIVE = f"{BIN}/asteroid_v1.0_multistart"
STOCK_X86 = f"{BIN}/asteroid_v1.0_start"            # cast.py's ASTEROID
PG_SEARCH = f"{BIN}/asteroid_v1.0_pg"
LOWMEM = f"{BIN}/asteroid_lowmem_pg"                # compact/lazy build with the PG patch (arm64); no --score-only
BACKENDS = {"lowmem": (LOWMEM, LOWMEM), "classic": (STOCK_NATIVE, PG_SEARCH)}   # (stock search, PG search)
PG_SCORE = f"{BIN}/prec.asteroid_score_pg_arm64"
STOCK_SCORE = f"{BIN}/prec.asteroid_score_arm64"
KAPPA = 1.394                                        # screen_PG_T0g.KAPPA
SWITCH = 0.03                                        # screen_PG_T2.gval
FASTME2_R = r"""
suppressMessages(library(ape))
a <- commandArgs(TRUE)
for (k in seq(1, length(a), by = 2)) {
  tryCatch({
    C <- as.matrix(read.csv(a[k], row.names=1, check.names=FALSE))
    write.tree(fastme.bal(C, nni=TRUE, spr=TRUE), a[k + 1])
  }, error = function(e) NULL)
}
"""


# ---------------------------------------------------------------- profiling (optional)
class Prof:
    """CPU per stage: self (process_time) and children (RUSAGE_CHILDREN) deltas; off unless enabled."""

    def __init__(self, on=False):
        self.on, self.rows = on, []

    def __call__(self, name):
        return _Stage(self, name)


class _Stage:
    def __init__(self, p, name):
        self.p, self.name = p, name

    def __enter__(self):
        if self.p.on:
            self.s, self.c = time.process_time(), resource.getrusage(resource.RUSAGE_CHILDREN)
        return self

    def __exit__(self, *a):
        if self.p.on:
            c = resource.getrusage(resource.RUSAGE_CHILDREN)
            self.p.rows.append({"stage": self.name, "self_cpu": time.process_time() - self.s,
                                "child_cpu": (c.ru_utime - self.c.ru_utime) + (c.ru_stime - self.c.ru_stime)})
        return False


# ---------------------------------------------------------------- copies (verbatim, see the docstring)
def write_csv(path, M, taxa):
    """corrected.write_csv."""
    with open(path, "w") as f:
        f.write("," + ",".join(taxa) + "\n")
        for t, row in zip(taxa, M):
            f.write(t + "," + ",".join("NA" if np.isnan(x) else f"{x:.6g}" for x in row) + "\n")


def read_csv(path):
    """tree_free.read_csv."""
    return np.array([[np.nan if x == "NA" else float(x) for x in l.strip().split(",")[1:]] for l in list(open(path))[1:]])


def average(G, weights=None):
    """corrected.average."""
    w = np.ones(len(G)) if weights is None else weights
    present = ~np.isnan(G)
    num = np.nansum(G * w[:, None, None], axis=0)
    den = (present * w[:, None, None]).sum(axis=0)
    D = np.where(den > 0, num / np.maximum(den, 1e-12), np.nan)
    np.fill_diagonal(D, 0)
    return D


def calibrated_fill(D, FT):
    """corrected.calibrated_fill."""
    m = ~np.isnan(D) & ~np.eye(len(D), dtype=bool)
    b, a = np.polyfit(FT[m], D[m], 1)
    return np.maximum(a + b * FT, 0.0)  # internode distances cannot be negative


def sp_fill(D):
    """cast.sp_fill: shortest-path fill (Floyd-Warshall over the observed pairs); unreachable pairs get 2 * max(D)."""
    W = np.where(np.isnan(D), np.inf, D)
    np.fill_diagonal(W, 0)
    for k in range(len(D)):
        W = np.minimum(W, W[:, k:k + 1] + W[k:k + 1, :])
    F = np.where(np.isinf(W), 2 * np.nanmax(D), W)
    F = np.where(np.isnan(D), F, D)
    np.fill_diagonal(F, 0)
    return F


def strip_bl(nw):
    """screen_PG_T0.strip_bl."""
    return re.sub(r"\)[^(),;:]+", ")", re.sub(r":[^(),;]+", "", nw.strip()))


def write_matrix(path, M, taxa):
    """screen_PG_T0.write_matrix (reversed taxon order, %.17g)."""
    order = list(range(len(taxa)))[::-1]
    with open(path, "w") as f:
        f.write("," + ",".join(taxa[i] for i in order) + "\n")
        for i in order:
            f.write(taxa[i] + "," + ",".join("%.17g" % M[i, j] for j in order) + "\n")


class _UTree:
    """terrace_select.UTree's constructor (unrooted binary tree as an adjacency list; leaves 0..n-1 in taxa order)."""

    def __init__(self, newick, taxa):
        t = dendropy.Tree.get(data=newick, schema="newick", rooting="force-unrooted", preserve_underscores=True)
        idx = {x: i for i, x in enumerate(taxa)}
        self.n = n = len(taxa)
        self.adj = {}
        nxt = [n]

        def nid(v):
            if v.is_leaf():
                return idx[v.taxon.label]
            if not hasattr(v, "_id"):
                v._id = nxt[0]; nxt[0] += 1
            return v._id
        for v in t.preorder_node_iter():
            if v.parent_node is not None:
                a, b = nid(v), nid(v.parent_node)
                self.adj.setdefault(a, set()).add(b); self.adj.setdefault(b, set()).add(a)
        # suppress a degree-2 root
        for v in [v for v, nb in self.adj.items() if v >= n and len(nb) == 2]:
            a, b = self.adj.pop(v)
            self.adj[a].discard(v); self.adj[b].discard(v); self.adj[a].add(b); self.adj[b].add(a)
        assert all(len(nb) == 3 for v, nb in self.adj.items() if v >= n), "tree not binary"


def fitch_vec(t, P):
    """gated2.fitch_vec."""
    root = next(v for v in t.adj if v >= t.n)
    order, stack, parent = [], [root], {root: None}
    while stack:
        v = stack.pop(); order.append(v)
        for w in t.adj[v]:
            if w != parent[v]:
                parent[w] = v; stack.append(w)
    s0, s1, cost = {}, {}, np.zeros(P.shape[1], int)
    for v in reversed(order):
        if v < t.n:
            s1[v] = P[v]; s0[v] = ~P[v]
            continue
        a0 = a1 = None
        for w in t.adj[v]:
            if w == parent[v]:
                continue
            if a0 is None:
                a0, a1 = s0[w], s1[w]
                continue
            i0, i1 = a0 & s0[w], a1 & s1[w]
            empty = ~(i0 | i1)
            cost += empty
            a0, a1 = np.where(empty, a0 | s0[w], i0), np.where(empty, a1 | s1[w], i1)
        s0[v], s1[v] = a0, a1
    return cost


def _gene_row_dendropy(line, idx, n):
    """corrected.gene_matrices' per-tree code: (G row float32 n x n with NaN, presence bool n)."""
    G = np.full((n, n), np.nan, dtype=np.float32)
    P = np.zeros(n, dtype=bool)
    t = dendropy.Tree.get(data=line, schema="newick", rooting="force-unrooted")
    t.collapse_basal_bifurcation()
    for e in t.postorder_edge_iter():
        e.length = 1.0
    pdm = t.phylogenetic_distance_matrix()
    leaves = [x.taxon for x in t.leaf_node_iter()]
    ix = [idx[x.label] for x in leaves]
    P[ix] = True
    for a in range(len(leaves)):
        for b in range(a + 1, len(leaves)):
            G[ix[a], ix[b]] = G[ix[b], ix[a]] = pdm.distance(leaves[a], leaves[b]) - 1
    return G, P


# ---------------------------------------------------------------- lever 1: one parse
def parse_genes(genes):
    """One dendropy parse per non-blank line. Returns (taxa, encs, lines): taxa = cast.py's sorted label set; encs[g] =
    (postorder sequence, needs_fallback): a leaf is its label (str), an internal node its child count (int); the seed
    node is last. needs_fallback marks trees whose split-based internode counts may differ from dendropy's distance
    matrix (see the module docstring)."""
    lines = [l for l in open(genes) if l.strip()]
    encs, labels = [], set()
    for line in lines:
        t = dendropy.Tree.get(data=line, schema="newick", rooting="force-unrooted")
        seq, kids = [], []
        for nd in t.postorder_node_iter():
            if nd.is_leaf():
                seq.append(nd.taxon.label); kids.append(0)
                labels.add(nd.taxon.label)
            else:
                ch = nd.child_nodes()
                seq.append(len(ch)); kids.append(len(ch))
        seed = t.seed_node
        bad = any(k == 1 for k in kids)
        if not bad and not seed.is_leaf():
            ch = seed.child_nodes()
            if len(ch) == 2 and all(len(c.child_nodes()) < 2 for c in ch):
                bad = True
        encs.append((seq, bad))
    return sorted(labels), encs, lines


def gene_splits_all(encs, taxa):
    """[(L, splits)] per gene, equal to detect2.gene_splits(line, idx) (same set construction, same insertion order)."""
    idx = {x: i for i, x in enumerate(taxa)}
    out = []
    for seq, _ in encs:
        stack, ms = [], []
        for x in seq:
            if isinstance(x, str):
                m = 1 << idx[x]
            else:
                ch = stack[len(stack) - x:]
                del stack[len(stack) - x:]
                m = sum(ch)
            stack.append(m); ms.append(m)
        L = ms.pop()            # seed node (gene_splits skips it in ms)
        out.append((L, {min(m, L ^ m) for m in ms} | {min(L ^ m, m) for m in ms}))
    return out


def _bits(masks, n):
    nb = (n + 7) // 8
    B = np.frombuffer(b"".join(m.to_bytes(nb, "little") for m in masks), np.uint8).reshape(len(masks), nb)
    return np.unpackbits(B, axis=1, bitorder="little")[:, :n]


def gene_internode(L, S, n):
    """(ix, internode counts among the gene's taxa) from its splits; float64, diagonal -1 (unused)."""
    ix = np.nonzero(_bits([L], n)[0])[0]
    R = _bits(list(S), n)[:, ix].astype(float)
    X = R.T @ (1.0 - R)
    return ix, X + X.T - 1.0


def gene_D(gs, encs, lines, taxa, want_G=False):
    """D = corrected.average(corrected.gene_matrices(...)[0]) without building G (unless want_G: then (D, G, P) with
    G, P equal to gene_matrices' arrays)."""
    n = len(taxa)
    idx = {x: i for i, x in enumerate(taxa)}
    num, den = np.zeros((n, n)), np.zeros((n, n))
    G = np.full((len(gs), n, n), np.nan, dtype=np.float32) if want_G else None
    P = np.zeros((len(gs), n), dtype=bool) if want_G else None
    for g, ((L, S), (_, bad)) in enumerate(zip(gs, encs)):
        if bad:
            Gg, Pg = _gene_row_dendropy(lines[g], idx, n)
            ix = np.nonzero(Pg)[0]
            V = Gg[np.ix_(ix, ix)].astype(float)
            ok = ~np.isnan(V)
            sub = np.ix_(ix, ix)
            num[sub] += np.where(ok, V, 0.0); den[sub] += ok
            if want_G:
                G[g], P[g] = Gg, Pg
            continue
        if bin(L).count("1") < 2:
            if want_G:
                P[g, np.nonzero(_bits([L], n)[0])[0]] = True
            continue
        ix, Q = gene_internode(L, S, n)
        sub = np.ix_(ix, ix)
        num[sub] += Q; den[sub] += 1.0
        if want_G:
            Gg = Q.astype(np.float32); np.fill_diagonal(Gg, np.nan)
            G[g][sub] = Gg; P[g, ix] = True
    np.fill_diagonal(den, 0.0)
    D = np.where(den > 0, num / np.maximum(den, 1e-12), np.nan)
    np.fill_diagonal(D, 0)
    return (D, G, P) if want_G else D


# ---------------------------------------------------------------- stage 1
def cal_fill(D, taxa, prefix):
    """cast.cal_fill with fast_cal.upgma_star and fast_cal.internode (= fast_cal.cal_fill without importing corrected)."""
    up = f"{prefix}.upgma.tre"
    open(up, "w").write(FC.upgma_star(D, taxa) + "\n")
    F = np.where(np.isnan(D), calibrated_fill(D, FC.internode(up, taxa)), D)
    np.fill_diagonal(F, 0)
    return F


def fastme_all(fills, taxa, prefix):
    """tree_free.fastme on each fill, in one Rscript session. Returns {s: <prefix>.<s>.tre or None}."""
    rs = f"{HERE}/fastme_fill2.R"
    if not os.path.exists(rs) or open(rs).read() != FASTME2_R:
        tmp = f"{rs}.{os.getpid()}"
        open(tmp, "w").write(FASTME2_R)
        os.replace(tmp, rs)
    args = []
    for s, F in fills.items():
        write_csv(f"{prefix}.{s}.csv", F, taxa)
        args += [f"{prefix}.{s}.csv", f"{prefix}.{s}.tre"]
    subprocess.run(["Rscript", rs] + args, capture_output=True)
    return {s: (f"{prefix}.{s}.tre" if metrics.ok(f"{prefix}.{s}.tre") else None) for s in fills}


def stage1(genes, prefix, npz_cache=False, prof=None):
    """cast.py stage 1 with levers 1 and 5. Returns {"taxa", "gs", "D", "fills", "starts"}."""
    prof = prof or Prof()
    with prof("parse"):
        taxa, encs, lines = parse_genes(genes)
        gs = gene_splits_all(encs, taxa)
    with prof("gene_D"):
        cache = genes + ".genes.npz"
        if npz_cache and os.path.exists(cache):
            z = np.load(cache); D = average(z["G"])
        elif npz_cache:
            D, G, P = gene_D(gs, encs, lines, taxa, want_G=True)
            np.savez_compressed(cache, G=G, P=P)
            del G
        else:
            D = gene_D(gs, encs, lines, taxa)
    with prof("write_D"):
        write_csv(f"{prefix}.D.csv", D, taxa)
        np.fill_diagonal(D, 0)
    with prof("fills"):
        fills = {"cal": cal_fill(D, taxa, f"{prefix}.cal")}
        if np.isnan(D).any():
            fills["sp"] = sp_fill(D)
    with prof("fastme"):
        starts = fastme_all(fills, taxa, prefix)
    return {"taxa": taxa, "gs": gs, "D": D, "fills": fills, "starts": starts}


# ---------------------------------------------------------------- switch and pseudo-gene
def weights(gs, n, seed):
    """run_PG_real.setup's weight part: (Pk, w) with w = char_weights_fast(gs, n, seed)[keep]."""
    import fast_weights as FW
    P = np.array([[bool(Lg >> i & 1) for i in range(n)] for Lg, _ in gs], bool).T
    w = FW.char_weights_fast(gs, n, seed)
    keep = ~(P.all(0) | (~P).all(0))
    return P[:, keep], w[keep]


def switch(w):
    """(g, w_mean): g = 1 if w_mean >= 0.03 (screen_PG_T2.gval)."""
    wm = float(w.mean()) if len(w) else 0.0
    return (1.0 if wm >= SWITCH else 0.0), wm


def run_scorer(binary, genes, trees_file, prefix, extra=None):
    """screen_PG_T0.run_scorer."""
    cmd = [binary, "-i", genes, "-t", trees_file, "-p", prefix, "--score-only"] + (["--extra-matrix", extra] if extra else [])
    subprocess.run(cmd, check=True, capture_output=True)
    return [float(x) for x in open(f"{prefix}.exactScores.txt") if x.strip()]


def run_search(binary, genes, start, prefix, extra=None):
    """Asteroid from a start file; returns (best tree path, printed score string)."""
    cmd = [binary, "-i", genes, "-t", start, "-p", prefix] + (["--extra-matrix", extra] if extra else [])
    subprocess.run(cmd, check=True, capture_output=True)
    return f"{prefix}.bestTree.newick", open(f"{prefix}.scores.txt").read().split()[0]


def a_sp(genes, spf, taxa, prefix, fastscore=False):
    """|A_SP|: the stock C++ scorer on the SP start without branch lengths (lever 7), or FastScore (--fastscore)."""
    if fastscore:
        from constrained_search import FastScore
        return abs(FastScore(genes, taxa)(_UTree(open(spf).read(), taxa)))
    f = f"{prefix}.sp_nobl.nwk"
    open(f, "w").write(strip_bl(open(spf).read().strip().splitlines()[0]) + "\n")
    return abs(run_scorer(STOCK_SCORE, genes, f, f"{prefix}.sp_score")[0])


def pg_H(Pk, w, h_threads=None):
    """H = (Pf w) (1 - Pf)^T + its transpose (run_PG_real.setup). The BLAS product's last bits depend on the number of
    OpenBLAS threads (1, 2, 3, 4, 6 and 10 threads gave six different H on t1__500K_5_true_O1). h_threads = None uses
    the process setting (1 here); h_threads = N runs this product alone with N threads (threadpoolctl), e.g. 10 = the
    default on the 10-core laptop where the stored screen_PG_cal / run_PG_real runs were made."""
    Pf = Pk.astype(float)
    if h_threads:
        from threadpoolctl import threadpool_limits
        with threadpool_limits(limits=int(h_threads), user_api="blas"):
            H = (Pf * w) @ (1 - Pf).T
    else:
        H = (Pf * w) @ (1 - Pf).T
    return H + H.T


def pg_matrix(genes, Dfile, taxa, spf, Pk, w, prefix, fastscore=False, prof=None, h_threads=None):
    """run_PG_real.setup's H, Fcal (from the D file) and normalisers, then M = screen_PG_T2.matrix(c, 1), written by
    write_matrix to <prefix>.M.csv. Returns (M file, (a, b, p))."""
    prof = prof or Prof()
    with prof("pg_H_Fcal"):
        H = pg_H(Pk, w, h_threads)
        D = read_csv(Dfile)
        np.fill_diagonal(D, 0)
        Fcal = cal_fill(D, taxa, f"{prefix}.pg.cal")
    with prof("pg_A_SP"):
        a = a_sp(genes, spf, taxa, prefix, fastscore)
    with prof("pg_B_PA"):
        sp = _UTree(open(spf).read(), taxa)
        b = float((Fcal * np.power(2.0, -FC.utree_dist(sp))).sum())
        p = max(float(fitch_vec(sp, Pk).sum()), 1.0)
    if not (all(np.isfinite(x) for x in (a, b, p)) and b > 0 and p > 0):
        return None, (a, b, p)
    with prof("pg_matrix_write"):
        M = 1.0 * (0.2 * a / b * Fcal + 0.5 * KAPPA * a / p * H)
        mf = f"{prefix}.M.csv"
        write_matrix(mf, M, taxa)
    return mf, (a, b, p)


# ---------------------------------------------------------------- stage 2
def stage2(genes, prefix, taxa, starts, g, Dfile=None, Pk=None, w=None, stock=LOWMEM, fastscore=False,
           prof=None, h_threads=None, pg=LOWMEM):
    """starts: {"cal": file or None, "sp": file or None}. g = 0: cast.py's stage 2 (stock runs, printed-score pick, a tie
    to Cal). g = 1: PGc1 (patched runs from Cal and r0 = SP start or, without one, the Cal start; patched rescore; a tie
    to Cal). Returns {"pick", "tree" (path), "score", "g", ...}."""
    prof = prof or Prof()
    if g:
        r0 = starts.get("sp") or starts.get("cal")
        mf, norm = pg_matrix(genes, Dfile, taxa, r0, Pk, w, prefix, fastscore, prof, h_threads)
        if mf is not None:
            ends = {}
            with prof("ast_pg"):
                ends["r0"] = run_search(pg, genes, r0, f"{prefix}.pg_r0", mf)[0]
                cal = starts.get("cal")
                if cal is not None:
                    ends["cal"] = ends["r0"] if cal == r0 else run_search(pg, genes, cal, f"{prefix}.pg_cal", mf)[0]
            labs = [l for l in ("cal", "r0") if l in ends]
            with prof("pg_rescore"):
                f = f"{prefix}.pgc1_cands.nwk"
                open(f, "w").write("".join(strip_bl(open(ends[l]).read()) + "\n" for l in labs))
                ex = run_scorer(PG_SCORE, genes, f, f"{prefix}.pgc1_rescore", mf)
            bi = int(np.argmax(ex))
            return {"g": g, "pick": labs[bi], "tree": ends[labs[bi]], "score": dict(zip(labs, ex)), "norm": list(norm),
                    "matrix": mf, "binary": os.path.basename(pg)}
        # unusable normalisers (M would hold inf/NaN): stock path, recorded
        res = stage2(genes, prefix, taxa, starts, 0.0, stock=stock, prof=prof, pg=pg)
        res.update(norm=list(norm), note="normalisers unusable; stock path")
        return res
    runs = {}
    with prof("ast_stock"):
        for s in ("cal", "sp"):
            if starts.get(s) is None:
                continue
            t, sc = run_search(stock, genes, starts[s], f"{prefix}.cast_{s}")
            runs[s] = (t, float(sc))
    if not runs:
        raise RuntimeError("stage 1 failed for both fills")
    pick = max(sorted(runs), key=lambda s: runs[s][1])   # "cal" sorts first, so a tie goes to Cal
    return {"g": g, "pick": pick, "tree": runs[pick][0], "score": {s: r[1] for s, r in runs.items()},
            "binary": os.path.basename(stock)}


def run(genes, prefix, seed=None, studies=None, x86_stock=False, fastscore=False, npz_cache=False, profile=False,
        h_threads=None, backend="lowmem"):
    """The whole pipeline (the CLI). Returns (final tree path, result dict)."""
    prof = Prof(profile)
    seed = seed if seed is not None else os.path.basename(os.path.dirname(os.path.abspath(genes)))
    st = stage1(genes, prefix, npz_cache, prof)
    for s, v in st["starts"].items():
        if v is None:
            print(f"stage 1 ({s}) failed: FastME returned no tree", file=sys.stderr)
    with prof("weights"):
        Pk, w = weights(st["gs"], len(st["taxa"]), seed)
        g, wm = switch(w)
    stock, pg = BACKENDS[backend]
    res = stage2(genes, prefix, st["taxa"], st["starts"], g, f"{prefix}.D.csv", Pk, w,
                 STOCK_X86 if x86_stock else stock, fastscore, prof, h_threads, pg)
    with prof("pick_io"):
        shutil.copy(res["tree"], f"{prefix}.cast.tre")
        out = {"score": res["score"], "pick": res["pick"], "g": g, "w_mean": wm, "method": "PGc1", "seed": seed,
               "binary": res["binary"]}
        if h_threads:
            out["h_blas_threads"] = int(h_threads)
        for k in ("norm", "note"):
            if k in res:
                out[k] = res[k]
        final = f"{prefix}.cast.tre"
        if studies is not None:
            import study_refine
            try:
                final, out["refine"] = study_refine.refine(genes, study_refine.read_labels(studies), final, prefix)
            except Exception as e:  # keep the tree if the refinement breaks (cast.py's rule)
                out["refine"] = {"used": False, "reason": f"error: {e!r}"}
        json.dump(out, open(f"{prefix}.cast.json", "w"), indent=1)
    if profile:
        json.dump(prof.rows, open(f"{prefix}.profile.json", "w"), indent=1)
    return final, out


def main(argv):
    args = list(argv)
    opt = {}
    for flag in ("--seed", "--studies", "--h-blas-threads", "--backend"):
        if flag in args:
            k = args.index(flag)
            opt[flag] = args[k + 1]
            del args[k:k + 2]
    flags = {a for a in args if a.startswith("--")}
    args = [a for a in args if not a.startswith("--")]
    unknown = flags - {"--x86-stock", "--fastscore", "--npz-cache", "--profile"}
    if len(args) != 2 or unknown or opt.get("--backend", "lowmem") not in BACKENDS:
        sys.exit(__doc__)
    final, _ = run(args[0], args[1], seed=opt.get("--seed"), studies=opt.get("--studies"),
                   x86_stock="--x86-stock" in flags, fastscore="--fastscore" in flags,
                   npz_cache="--npz-cache" in flags, profile="--profile" in flags,
                   h_threads=opt.get("--h-blas-threads"), backend=opt.get("--backend", "lowmem"))
    print(final)


if __name__ == "__main__":
    main(sys.argv[1:])
