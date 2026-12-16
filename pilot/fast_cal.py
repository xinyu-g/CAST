"""Opt-in exact (bit-identical) replacements for the slow steps of the calibrated fill and the PGsw setup (2026-12-13).

Nothing here changes any other module. corrected.py, metrics.py, terrace_select.py, cast.py, run_PG_real.py and the
screen_*.py files keep their own code paths, and this module does not patch them at import time or later. A caller
opts in by calling these functions instead of the originals.

Drop-ins (each returns the same dtype, shape and bytes as the original on the same input)
  path_lengths(splits, n)        metrics.path_lengths
  internode(tree_file, taxa)     corrected.internode
  upgma_star(D, taxa)            corrected.upgma_star                (same Newick string)
  cal_fill(D, taxa, prefix)      cast.cal_fill                       (same array; same <prefix>.upgma.tre bytes)
  utree_dist(t)                  terrace_select.UTree.dist, i.e. t.dist() for a UTree t
  tree_dist_file(newick, taxa)   UTree(open(newick).read(), taxa).dist(), from the file's splits
  setup_fast(name, L, tmp)       run_PG_real.setup                   (same dict entries; same matrix M bytes)
  weights(name, genes, taxa), switch_g(w)   the weight part of setup and PGsw's switch g (w_mean >= 0.03)
  pgc1_fast(...)                 PGc1 of screen_PG_cal; with g = 0 it returns CAST's own tree by CAST's printed-score
                                 rule without computing H, Fcal, normalisers or M (see its docstring)
  cast_stage1(genes, prefix)     stage 1 of cast.main (D, the Cal and SP fills, FastME on each), with cal_fill
  cast_fast(genes, prefix)       cast.main without --studies, with stage 1 from cast_stage1 (stage 2 unchanged)
The speed comparisons of CAST and PGsw give both methods these functions (cast_stage1 / cast_fast for CAST,
setup_fast for PGsw). sp_fill, gene_matrices, calibrated_fill (np.polyfit), FastME and Asteroid are the originals.

Why each is exact
  path_lengths   The original forms S^T (1 - S) + (1 - S)^T S + 2 with int32 matrix products (numpy's integer
                 matmul has no BLAS). Here S is float64 and X = S^T (1 - S) uses BLAS; (1 - S)^T S = X^T. Every entry
                 of X is a sum of 0/1 products, at most the number of splits (< n), so every partial sum is an
                 integer below 2^53 and exact in float64 in any summation order (FMA, blocking, threads). The cast to
                 int32 is exact, and the diagonal is set to 0 as before.
  internode      path_lengths(...) - 1.0 on the same read_splits output, as in the original (float64).
  upgma_star     The original merges the pair given by np.nanargmin over M[alive][:, alive], i.e. the first minimum
                 in row-major order, with alive kept in increasing index order; dead rows and columns and the
                 diagonal are NaN. That is the first minimum in row-major order over the original indices among
                 the non-NaN entries. Here each row keeps its minimum and the first column attaining it (NaN read as
                 +inf, as nanargmin does); after a merge of (i, j), rows whose cached column was i or j, and row i,
                 are recomputed, and every other row compares only the new column-i value (a tie goes to the lower
                 column index). The smallest cached row minimum (first row on a tie) and its column are then the
                 original's pair. The merge arithmetic is the original's line, unchanged; when every alive entry is
                 NaN both pick alive[0], alive[1].
  cal_fill       cast.cal_fill with the two functions above; corrected.calibrated_fill is called unchanged.
  utree_dist     UTree is binary with no degree-2 node (its constructor suppresses the root and asserts degree 3),
                 so the BFS edge count between two leaves is 2 leaf edges plus the internal edges on the path, and an
                 internal edge lies on the path exactly when its split separates the two leaves. Splits are read off
                 the adjacency in one traversal; the counts are integers, so the float64 result is the same bytes.
                 n < 3 falls back to t.dist().
  setup_fast     run_PG_real.setup line for line, with cast.cal_fill -> cal_fill and sp.dist() -> utree_dist(sp).
  pgc1_fast      g = 1: screen_PG_cal's PGc1 steps with setup_fast. g = 0: CAST's own result by CAST's own rule, so
                 equal to CAST by definition; screen_PG_cal's PGc1 (17-digit pick) equalled CAST on 504/504 stored
                 g = 0 datasets, so the shortcut also equals the screened arm there.

Evidence (prototype, then this module's checks)
  - Prototype: w, H, Fcal, Pk, norm, w_mean, the UPGMA Newick, the M CSV bytes (g = 0 and 1), internode and dist
    arrays identical on all 16 real sets of run_PG_real; upgma/internode/dist identical on 40 simulated sets and the
    UPGMA string on 300 random tie-heavy integer matrices with 0-95% NaN. pyron_Squamata setup 222 s -> 7.4 s.
  - Module checks (check script): every function against its original on the 560 T1
    datasets (screen_PG_T0g.all_dirs), on 1000-taxon njm1000 inputs, and cast_stage1 against the stored stage-1
    files of tri_start.py (tri3.*) and of the real sets. Results in that directory (summary.json).
  - End to end (PGsw on the 16 real sets with setup_fast, M bytes, end trees, rescore): verify_fast_cal_e2e.py.

Usage (opt-in)
  import fast_cal as FC
  F = FC.cal_fill(D, taxa, prefix)                 # instead of cast.cal_fill
  c = FC.setup_fast(name, run_PG_real.layout(name), tmp)   # instead of run_PG_real.setup
  python fast_cal.py cast <genes> <prefix>         # cast.py (no --studies) with the fast stage 1
"""
import json, os, shutil, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)


# ---------------------------------------------------------------- path lengths
def _paths_from_rows(S, n):
    """S: float64 (k, n) 0/1 split rows -> int32 (n, n) leaf-to-leaf edge counts (see the module docstring)."""
    X = S.T @ (1.0 - S)
    P = (X + X.T + 2.0).astype(np.int32)
    np.fill_diagonal(P, 0)
    return P


def path_lengths(splits, n):
    """metrics.path_lengths, exactly: edges between every pair of taxa (nontrivial splits separating them + 2)."""
    S = np.zeros((len(splits), n))
    for k, s in enumerate(splits):
        S[k, list(s)] = 1.0
    return _paths_from_rows(S, n)


def internode(tree_file, taxa):
    """corrected.internode, exactly: internal nodes on the path between every pair of taxa (float64)."""
    import metrics
    return path_lengths(metrics.read_splits(tree_file, taxa), len(taxa)) - 1.0


# ---------------------------------------------------------------- UPGMA*
def upgma_star(D, taxa):
    """corrected.upgma_star, exactly (same Newick string), with cached row minima instead of a full nanargmin."""
    n = len(taxa)
    M = np.array(D, dtype=float); np.fill_diagonal(M, np.nan)
    size, name, alive = [1] * n, list(taxa), list(range(n))
    if n < 2:
        return name[alive[0]] + ";"
    W = np.where(np.isnan(M), np.inf, M)
    am = W.argmin(1)                      # first column attaining the row minimum
    rm = W[np.arange(n), am]
    dead = np.zeros(n, bool)
    while len(alive) > 1:
        rmd = np.where(dead, np.inf, rm)
        x = int(rmd.argmin())
        if not np.isfinite(rmd[x]):       # every alive entry NaN
            i, j = alive[0], alive[1]
        else:
            i, j = x, int(am[x])
        di, dj = M[i], M[j]
        new = np.where(np.isnan(di), dj, np.where(np.isnan(dj), di, (size[i] * di + size[j] * dj) / (size[i] + size[j])))
        M[i], M[:, i] = new, new
        M[i, i] = np.nan
        M[j], M[:, j] = np.nan, np.nan
        size[i] += size[j]; name[i] = f"({name[i]},{name[j]})"
        alive.remove(j)
        dead[j] = True
        W[j, :] = np.inf; W[:, j] = np.inf
        wi = np.where(np.isnan(M[i]), np.inf, M[i])
        W[i, :] = wi; W[:, i] = wi
        redo = (am == i) | (am == j)
        redo[i] = True
        redo &= ~dead
        other = ~redo & ~dead
        better = other & ((wi < rm) | ((wi == rm) & (i < am)))
        am[better] = i; rm[better] = wi[better]
        idx = np.nonzero(redo)[0]
        if len(idx):
            a2 = W[idx].argmin(1); am[idx] = a2; rm[idx] = W[idx, a2]
    return name[alive[0]] + ";"


def cal_fill(D, taxa, prefix):
    """cast.cal_fill, exactly: one-round calibrated fill from the UPGMA* tree (writes <prefix>.upgma.tre)."""
    import corrected as co
    up = f"{prefix}.upgma.tre"
    open(up, "w").write(upgma_star(D, taxa) + "\n")
    F = np.where(np.isnan(D), co.calibrated_fill(D, internode(up, taxa)), D)
    np.fill_diagonal(F, 0)
    return F


# ---------------------------------------------------------------- tree distances
def utree_dist(t):
    """terrace_select.UTree.dist, exactly: leaf-to-leaf edge counts (float64) of a UTree t."""
    n = t.n
    if n < 3:
        return t.dist()
    adj = t.adj
    below, parent, order, stack = {}, {0: None}, [], [0]     # root at leaf 0, so no split contains taxon 0
    while stack:
        v = stack.pop(); order.append(v)
        for w in adj[v]:
            if w != parent[v]:
                parent[w] = v; stack.append(w)
    rows = []
    for v in reversed(order):
        m = (1 << v) if v < n else 0
        for w in adj[v]:
            if w != parent[v]:
                m |= below[w]
        below[v] = m
        p = parent[v]
        if v >= n and p is not None and p >= n:                   # internal edge p-v
            rows.append(m)
    nb = (n + 7) // 8
    S = np.zeros((len(rows), n))
    for k, m in enumerate(rows):
        S[k] = np.unpackbits(np.frombuffer(m.to_bytes(nb, "little"), np.uint8), bitorder="little")[:n]
    return _paths_from_rows(S, n).astype(float)


def tree_dist_file(newick_file, taxa):
    """UTree(open(newick_file).read(), taxa).dist(), exactly, from metrics.read_splits (binary trees, as UTree needs)."""
    import metrics
    return path_lengths(metrics.read_splits(newick_file, taxa), len(taxa)).astype(float)


# ---------------------------------------------------------------- PGsw setup
def weights(name, genes, taxa):
    """The weight part of run_PG_real.setup: (number of genes, Pk, w) with w = char_weights_fast(seed = name)[keep]."""
    from detect2 import gene_splits
    import fast_weights as FW
    n, idx = len(taxa), {x: i for i, x in enumerate(taxa)}
    gs = [gene_splits(l, idx) for l in open(genes) if l.strip()]
    P = np.array([[bool(Lg >> i & 1) for i in range(n)] for Lg, _ in gs], bool).T
    w = FW.char_weights_fast(gs, n, name)
    keep = ~(P.all(0) | (~P).all(0))
    return len(gs), P[:, keep], w[keep]


def switch_g(w):
    """PGsw's switch (screen_PG_T2.gval of setup's w_mean): (g, w_mean)."""
    wm = float(w.mean()) if len(w) else 0.0
    return (1.0 if wm >= 0.03 else 0.0), wm


def setup_fast(name, L, tmp, times=None, pre=None):
    """run_PG_real.setup with cal_fill and utree_dist; returns the same dict. times: optional dict for step timings.
    pre: optional (genes_n, Pk, w) from weights(name, L["genes"], taxa), to skip recomputing them."""
    import run_PG_real as R
    T = times if times is not None else {}
    t0 = time.time()
    taxa = open(L["D"]).readline().strip().split(",")[1:]
    n = len(taxa)
    ngs, Pk, w = pre if pre is not None else weights(name, L["genes"], taxa)
    gs = range(ngs)
    Pf = Pk.astype(float)
    H = (Pf * w) @ (1 - Pf).T
    H = H + H.T
    D = R.tf.read_csv(L["D"])
    off = ~np.eye(n, dtype=bool)
    miss = float(np.isnan(D[off]).mean())
    np.fill_diagonal(D, 0)
    T["weights_H"] = time.time() - t0
    t = time.time(); Fcal = cal_fill(D, taxa, f"{tmp}/cal"); T["cal_fill"] = time.time() - t
    big = n > R.BIG
    t = time.time()
    S = None if big else R.FastScore(L["genes"], taxa)
    spf = L["sp"] or L["cal"]
    c = {"d": L["d"], "name": name, "taxa": taxa, "n": n, "Pk": Pk, "w": w, "H": H, "Fcal": Fcal, "S": S, "spf": spf,
         "tmp": tmp, "big": big, "w_mean": float(w.mean()) if len(w) else 0.0, "missing": miss, "genes_n": len(gs)}
    sp = R.UTree(open(spf).read(), taxa)
    if big:
        f = f"{tmp}/sp_strip.nwk"
        open(f, "w").write(R.T0.strip_bl(open(spf).read().strip().splitlines()[0]) + "\n")
        a = abs(R.T0.run_scorer(R.PGSCORE, L["genes"], f, f"{tmp}/sp_score")[0])
    else:
        a = abs(S(sp))
    T["A_SP"] = time.time() - t
    t = time.time()
    b = float((Fcal * np.power(2.0, -utree_dist(sp))).sum())
    p = max(float(R.G2.fitch_vec(sp, Pk).sum()), 1.0)
    T["B_PA"] = time.time() - t
    c["norm"] = (a, b, p)
    T["setup_total"] = time.time() - t0
    return c


# ---------------------------------------------------------------- PGc1
def pgc1_fast(name, genes, Dfile, sp_start, cal_start, cast_sp, cast_cal, tmp, ends=None, times=None):
    """PGc1 of screen_PG_cal with an exact switch-off path.

    name      dataset name (seed of the weights, as in every PGsw screen: the run dir basename)
    sp_start  SP start tree file (r0), or None on a complete matrix (then r0 = cal_start, as run_PG_real.setup)
    cal_start CAST's Cal start tree file
    cast_sp, cast_cal  prefixes of CAST's two stage-2 runs (<prefix>.bestTree.newick / .scores.txt); cast_sp None if
              CAST had one start. Only read when g = 0.
    ends      optional {"cal": newick, "r0": newick} of already-run P searches: the g = 1 branch then only rescores
              them (used to check stored runs without new searches).
    Steps. The weights alone give g (switch_g). g = 0: no H, Fcal, normalisers, matrix or search; the result is CAST's
    own tree, picked by CAST's rule (higher printed score in scores.txt, a tie to Cal; run_PG_real.py:184), so it
    equals CAST by definition. On the 504 stored g = 0 datasets of screen_PG_cal (T1 205, guardset 284, real 15) the
    PGc1 arm (17-digit stock rescore of S_cal, S_r0, ties to Cal) picked the same tree as CAST.
    g = 1: as screen_PG_cal.search_all/pick_all for PGc1 with setup_fast: M = g (u_F Fcal + u_H H) written by
    screen_PG_T0.write_matrix, patched Asteroid (bin/asteroid_v1.0_pg --extra-matrix) from the Cal start and from r0
    (one run if they are the same file), candidates [cal, r0] rescored in one call by the patched scorer with M,
    highest 17-digit score wins, a tie to cal. The normalisers must be finite and b, p > 0 (M would otherwise hold
    0 * inf = NaN or inf).
    Returns {"g", "w_mean", "pick" ("cal" | "sp" for g = 0, "cal" | "r0" for g = 1), "tree" (newick), "score"
    (printed CAST scores for g = 0, the 17-digit rescores for g = 1), "matrix" (M file or None)}."""
    import screen_PG_T0 as T0, screen_PG_T2 as T2
    T = times if times is not None else {}
    t0 = time.time()
    taxa = open(Dfile).readline().strip().split(",")[1:]
    pre = weights(name, genes, taxa)
    g, wm = switch_g(pre[2])
    T["weights"] = time.time() - t0
    if g == 0:
        sc = {s: float(open(f"{p}.scores.txt").read().split()[0]) for s, p in (("sp", cast_sp), ("cal", cast_cal)) if p}
        pick = "cal" if sc["cal"] >= sc.get("sp", -np.inf) else "sp"
        tree = open(f"{cast_cal if pick == 'cal' else cast_sp}.bestTree.newick").read()
        T["total"] = time.time() - t0
        return {"g": g, "w_mean": wm, "pick": pick, "tree": tree, "score": sc, "matrix": None}
    L = {"d": os.path.dirname(genes), "genes": genes, "D": Dfile, "sp": sp_start, "cal": cal_start}
    c = setup_fast(name, L, tmp, times=T, pre=pre)
    a, b, p = c["norm"]
    assert all(np.isfinite(x) for x in (a, b, p)) and b > 0 and p > 0, f"normalisers not usable: {c['norm']}"
    t = time.time()
    mf = f"{tmp}/M.csv"
    T0.write_matrix(mf, T2.matrix(c, g), taxa)
    T["matrix_write"] = time.time() - t
    r0 = c["spf"]
    if ends is None:
        t = time.time()
        ends = {"r0": T0.run_search(T0.PG_SEARCH, genes, r0, f"{tmp}/P_r0", mf)[0]}
        ends["cal"] = ends["r0"] if cal_start == r0 else T0.run_search(T0.PG_SEARCH, genes, cal_start, f"{tmp}/P_cal", mf)[0]
        T["searches"] = time.time() - t
    labs = ["cal", "r0"]
    f = f"{tmp}/PGc1_cands.nwk"
    open(f, "w").write("".join(T0.strip_bl(ends[l]) + "\n" for l in labs))
    t = time.time()
    ex = T0.run_scorer(T0.PG_SCORE, genes, f, f"{tmp}/PGc1_rescore", mf)
    T["rescore"] = time.time() - t
    bi = int(np.argmax(ex))
    T["total"] = time.time() - t0
    return {"g": g, "w_mean": wm, "pick": labs[bi], "tree": ends[labs[bi]], "score": ex, "matrix": mf}


# ---------------------------------------------------------------- CAST
def cast_stage1(genes, prefix, fast=True, times=None, D=None, taxa=None):
    """Stage 1 of cast.main: taxa, D (corrected.gene_matrices + average; writes <prefix>.D.csv), the Cal fill
    (cal_fill if fast else cast.cal_fill) and, if D has a NaN, the SP fill (cast.sp_fill), then FastME on each
    (tree_free.fastme -> <prefix>.{cal,sp}.{csv,tre}). Pass taxa and D (diagonal already 0) to skip building D.
    Like cast.py, gene_matrices reads/writes the <genes>.genes.npz cache. Returns {"taxa", "D", "fills", "starts"};
    starts[s] is None when FastME returned no tree (cast.main then skips that start)."""
    import corrected as co, tree_free as tf, cast
    T = times if times is not None else {}
    if D is None:
        import dendropy
        t = time.time()
        taxa = sorted({l.taxon.label for line in open(genes) if line.strip()
                       for l in dendropy.Tree.get(data=line, schema="newick").leaf_node_iter()})
        G, _ = co.gene_matrices(genes, taxa)
        D = co.average(G)
        co.write_csv(f"{prefix}.D.csv", D, taxa)
        np.fill_diagonal(D, 0)
        T["D"] = time.time() - t
    t = time.time()
    fills = {"cal": (cal_fill if fast else cast.cal_fill)(D, taxa, f"{prefix}.cal")}
    T["cal_fill"] = time.time() - t
    if np.isnan(D).any():
        t = time.time(); fills["sp"] = cast.sp_fill(D); T["sp_fill"] = time.time() - t
    starts = {}
    for s, F in fills.items():
        t = time.time(); starts[s] = tf.fastme(F, taxa, f"{prefix}.{s}"); T[f"fastme_{s}"] = time.time() - t
    return {"taxa": taxa, "D": D, "fills": fills, "starts": starts}


def cast_fast(genes, prefix):
    """cast.main without --studies, with stage 1 from cast_stage1 (fast). Same files and return value (final tree)."""
    import cast
    st = cast_stage1(genes, prefix)
    runs = {}
    for s, start in st["starts"].items():
        if start is None:
            print(f"stage 1 ({s}) failed: FastME returned no tree", file=sys.stderr)
            continue
        runs[s] = cast.asteroid(genes, start, f"{prefix}.cast_{s}")
    if not runs:
        sys.exit("stage 1 failed for both fills")
    pick = max(sorted(runs), key=lambda s: runs[s][1])  # "cal" sorts first, so a tie goes to CAST-Cal
    shutil.copy(runs[pick][0], f"{prefix}.cast.tre")
    json.dump({"score": {s: r[1] for s, r in runs.items()}, "pick": pick}, open(f"{prefix}.cast.json", "w"), indent=1)
    return f"{prefix}.cast.tre"


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "cast":
        print(cast_fast(sys.argv[2], sys.argv[3]))
    else:
        sys.exit("usage: python fast_cal.py cast <gene trees> <output prefix>")
