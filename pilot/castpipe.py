"""castpipe (2026-12-14): the combined pipeline, one entry point. Gene trees only (no alignments, no species tree).

  (a) new CAST        new_cast.run: PGc1 with the exact engineering levers (fast_cal, the SWITCH early exit, fast_weights,
                      native arm64 searches), single-threaded. Writes <prefix>.cast.tre (the new CAST tree).
  (b) GFRI detector   screen_GFRI.stats on the gene taxon sets of genes.tre (taxa in < 5% of the lines; D1, D2 of the
                      pairwise gene-set Jaccard; fires iff |F| >= 2, D1 <= 0.0413 and D2 <= 0.2072). Not fired: the tree is the
                      new CAST tree, unchanged (bytes). Fired: FRI (screen_FRI: remove the flagged taxa, re-place each by
                      screen_FPL's P3 score, order taxa sharing an edge by the screen_FBL branch-length score) and the FRI tree is
                      the resolved tree.
  (c) partial output  (--partial, only when the detector fired) the backbone of the non-flagged taxa (new CAST tree restricted
                      to them) and, per flagged taxon, the placement set of backbone edges: the fewest edges in order of
                      calibrated probability whose mass is >= q (q = 0.90). Calibration = screen_PFRAG's frozen design-cell
                      (beta, eps) for est gene trees (PFRAG_CAL below, equal to results/full/PFRAG/design.pkl; check_PIPE
                      verifies). Cell = (--height, f); f is inferred as the nearest of 0.25/0.5/0.75 to |F|/n.

  python castpipe.py <genes.tre> <out prefix> [--seed NAME] [--bl-genes FILE] [--height 10M|500K] [--partial] [--q 0.9]
                     [--cast-tree FILE] [--backend lowmem|classic]
  --seed      dataset name used by new CAST's weights and by FRI's tie-break and the placement-set tie-break (default: the
              basename of the directory of genes.tre, as new_cast.py and the screens use)
  --bl-genes  gene trees WITH branch lengths for FRI's order of taxa sharing an edge (the lines of genes.tre are the same
              gene trees without branch lengths; screen_FRI used the source trees). Line g of genes.tre must be source g,
              else genes are matched in order (screen_FRI.matched_sources). Without it taxa sharing an edge are ordered by
              label (the screen_FRI 1000-taxon arm), and the tree can differ from the stored FRI rows.
  --cast-tree skip (a) and use this tree as the new CAST tree (component checks only)
Outputs: <prefix>.pipe.tre (resolved tree), <prefix>.pipe.json (decision, D1/D2, F, CPU per stage), and when the detector fired and
  --partial: <prefix>.backbone.tre and <prefix>.placement.json. Stage CPU = user+sys of this process and its children
  (resource.getrusage SELF + CHILDREN) between stage boundaries; "startup" = CPU before main (interpreter + imports of
  numpy, dendropy and new_cast); the screens' modules are imported lazily, inside stage (b) and only when the gate fires.
"""
import os, sys, re, json, time, resource, shutil, random, itertools, hashlib

import new_cast as NC              # sets the thread environment variables, imports numpy and dendropy
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TAU1, TAU2, THRESH = 0.0413, 0.2072, 0.05          # screen_GFRI
TOK = re.compile(r"[A-Za-z0-9_]+(?=[:,)])")
# screen_PFRAG calibrate(): est cells, 'place' (beta, eps), frozen in results/full/PFRAG/design.pkl (checked by check_PIPE)
PFRAG_CAL = {
    "10M|f25": (2.249339246682043, 0.0), "10M|f50": (2.8838527770061475, 0.0), "10M|f75": (1.7544331968002387, 0.0),
    "500K|f25": (1.6687351653614169, 0.01), "500K|f50": (1.8128427170031494, 0.01), "500K|f75": (2.0586074646105015, 0.0),
}


def cpu():
    a, b = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
    return a.ru_utime + a.ru_stime + b.ru_utime + b.ru_stime


class Acct:
    """CPU per stage: delta of cpu() between enter and exit."""

    def __init__(self):
        self.rows, self.t0 = {}, cpu()

    def stage(self, name):
        acct = self

        class _S:
            def __enter__(s):
                s.c = cpu()

            def __exit__(s, *a):
                acct.rows[name] = acct.rows.get(name, 0.0) + cpu() - s.c
                return False
        return _S()


# ---------------------------------------------------------------- (b) detector (screen_GFRI.stats, verbatim logic)
def taxa_sets(path):
    return [frozenset(TOK.findall(l)) for l in open(path) if l.strip()]


def detector(path):
    gs = taxa_sets(path)
    G = len(gs)
    allt = sorted(set().union(*gs)) if gs else []
    cnt = {t: sum(t in g for g in gs) for t in allt}
    F = [t for t in allt if cnt[t] < THRESH * G]
    out = {"G": G, "n": len(allt), "nF": len(F), "taxa": allt}
    if len(F) < 2:
        out.update(D1=None, D2=None, fire=False)
        return out
    gl = {t: {i for i, g in enumerate(gs) if t in g} for t in F}
    J = {}
    for a, b in itertools.combinations(F, 2):
        J[a, b] = J[b, a] = len(gl[a] & gl[b]) / len(gl[a] | gl[b])
    d1 = sum(J[a, b] for a, b in itertools.combinations(F, 2)) / (len(F) * (len(F) - 1) / 2)
    d2 = sum(max(J[a, b] for b in F if b != a) for a in F) / len(F)
    out.update(D1=d1, D2=d2, fire=bool(d1 <= TAU1 and d2 <= TAU2))
    return out


# ---------------------------------------------------------------- Newick from r0-rooted clade masks (screen_PFRAG.to_newick)
def to_newick(C, taxa, r0, full, pc):
    cl = sorted(set(C), key=lambda c: (-pc(c), c))
    par = {}
    for i, c in enumerate(cl):
        best = None
        for b in cl[:i]:
            if b != c and b & c == c and (best is None or pc(b) < pc(best)):
                best = b
        par[c] = best
    ch = {c: [] for c in cl}
    roots = []
    for c in cl:
        (roots if par[c] is None else ch[par[c]]).append(c)
    if len(roots) == 1 and roots[0] == full:
        roots = ch[roots[0]]

    def rend(c):
        if pc(c) == 1:
            return taxa[c.bit_length() - 1]
        return "(" + ",".join(rend(k) for k in ch[c]) + ")"
    return "(" + ",".join([taxa[r0]] + [rend(c) for c in roots]) + ");"


# ---------------------------------------------------------------- (b) FRI (screen_FRI.fri_core without the truth)
def fri(genes, cast_nw, name, bl_genes=None):
    """Returns a dict: tree (Newick of the FRI tree), taxa, F (indices), r0, bb, sc (|F| x K P3 scores), fi_i, place, edge info."""
    import screen_FRI as FR
    from screen_FBL import dtree, node_masks, rclades, restrict, patristic, splits_restricted, pc
    from screen_FPL import Backbone, pick, build_tree
    lines = [l.strip() for l in open(genes) if l.strip()]
    labs = sorted(set().union(*[frozenset(TOK.findall(l)) for l in lines]))
    idx = {x: i for i, x in enumerate(labs)}
    n, G = len(labs), len(lines)
    gsets, gmasks = [], []
    for l in lines:
        mg, Lg = node_masks(dtree(l), idx)
        gsets.append(Lg); gmasks.append(mg)
    cnt = np.array([sum((L >> i) & 1 for L in gsets) for i in range(n)])
    F = [i for i in range(n) if cnt[i] < THRESH * G]
    full = (1 << n) - 1
    Fm = sum(1 << x for x in F)
    Bm = full ^ Fm
    r0 = (Bm & -Bm).bit_length() - 1
    Bm_nr = Bm & ~(1 << r0)
    C = rclades(cast_nw, idx, r0)
    Bl = [i for i in range(n) if (Bm >> i) & 1]
    bb = Backbone(restrict(C, Bm_nr), n)
    Sub = bb.sub
    Strict = Sub & ~np.eye(bb.K, dtype=bool)
    genes_of = {x: [g for g in range(G) if (gsets[g] >> x) & 1] for x in F}
    sc = np.zeros((len(F), bb.K))
    place_fri, fi_i = {}, np.zeros(len(F), int)
    for j, x in enumerate(F):
        sc[j] = FR.p3_fast(bb, x, genes_of[x], gsets, gmasks, Bm, Sub, Strict)
        k = pick(sc[j], random.Random(f"fpl-{name}-P3-cast-{x}"), larger=True)
        place_fri[x], fi_i[j] = bb.cl[k], k
    srcT = None
    if bl_genes:
        src = [l for l in open(bl_genes) if l.strip()]
        cand = [dtree(s) for s in src[:G]]
        ok = len(src) >= G
        if ok:
            for g in range(G):
                ms, _ = node_masks(cand[g], idx)
                if splits_restricted(ms, gsets[g]) != splits_restricted(gmasks[g], gsets[g]):
                    ok = False
                    break
        srcT = cand if ok else FR.matched_sources(lines, src, idx)
    Pg = {}
    if srcT is not None:
        for x in F:
            for g in genes_of[x]:
                if g not in Pg and srcT[g] is not None:
                    D = patristic(srcT[g], idx, n)
                    pres = [i for i in range(n) if (gsets[g] >> i) & 1]
                    sub = D[np.ix_(pres, pres)]
                    Pg[g] = (D, sub[np.triu_indices(len(pres), 1)].mean())
    cache = {}

    def sfbl(x, c):
        if (x, c) in cache:
            return cache[x, c]
        vals = []
        for g in genes_of[x]:
            if g not in Pg:
                continue
            D, norm = Pg[g]
            if not norm > 0:
                continue
            Xs = [i for i in Bl if (c >> i) & 1 and (gsets[g] >> i) & 1]
            Ys = [i for i in Bl if not (c >> i) & 1 and (gsets[g] >> i) & 1]
            if Xs and Ys:
                vals.append((D[x, Xs].mean() - D[x, Ys].mean()) / norm)
        cache[x, c] = float(np.median(vals)) if vals else None
        return cache[x, c]
    okey = lambda x, c: (sfbl(x, c) is None, sfbl(x, c) or 0.0, labs[x])
    Cf = build_tree(bb, place_fri, okey, F, Bm_nr)
    return {"tree": to_newick(Cf, labs, r0, full ^ (1 << r0), pc), "taxa": labs, "F": F, "r0": r0, "bb": bb, "sc": sc,
            "fi_i": fi_i, "place": place_fri, "Bm_nr": Bm_nr, "n": n, "pc": pc, "bl_used": srcT is not None}


# ---------------------------------------------------------------- (c) backbone + placement sets (screen_PFRAG arm A)
def probs(sc, beta, eps):
    z = beta * sc
    z = z - z.max(1, keepdims=True)
    P = np.exp(z)
    P /= P.sum(1, keepdims=True)
    return (1 - eps) * P + eps / sc.shape[1]


def placement_sets(R, name, beta, eps, q):
    """PFRAG.sets_eval's set construction: order by -P, then the edge's distance to the FRI edge, then a seeded draw (one
    generator per data set, one draw of K numbers per fragment in order)."""
    bb, sc, F = R["bb"], R["sc"], R["F"]
    P = probs(sc, beta, eps)
    dfi = np.array([[bb.edge_dist(R["place"][x], e) for e in bb.cl] for x in F])
    rg = np.random.default_rng(int(hashlib.md5(name.encode()).hexdigest()[:8], 16))
    sets, sizes = [], []
    for j in range(P.shape[0]):
        order = np.lexsort((rg.random(P.shape[1]), dfi[j], -P[j]))
        cum = np.cumsum(P[j][order])
        k = int(min(np.searchsorted(cum, q - 1e-12) + 1, P.shape[1]))
        sets.append(order[:k].tolist()); sizes.append(k)
    return P, sets, sizes


def partial_output(R, name, height, q, prefix):
    pc, labs, bb = R["pc"], R["taxa"], R["bb"]
    n, F = R["n"], R["F"]
    f_hat = min((0.25, 0.5, 0.75), key=lambda f: abs(len(F) / n - f))
    cell = f"{height}|f{int(round(100 * f_hat))}"
    beta, eps = PFRAG_CAL[cell]
    P, sets, sizes = placement_sets(R, name, beta, eps, q)
    clade_labels = lambda c: [labs[i] for i in range(n) if (c >> i) & 1]
    bb_nw = to_newick(set(bb.cl), labs, R["r0"], R["Bm_nr"], pc)
    open(f"{prefix}.backbone.tre", "w").write(bb_nw + "\n")
    out = {"cell": f"est|{cell}", "beta": beta, "eps": eps, "q": q, "f_hat": f_hat, "n_edges": bb.K,
           "edge_clade_side": f"clade without {labs[R['r0']]}",
           "edges": [clade_labels(c) for c in bb.cl],
           "fragments": [{"taxon": labs[x], "fri_edge": int(R["fi_i"][j]), "set": sets[j], "set_size": sizes[j],
                          "set_mass": float(P[j][sets[j]].sum()), "prob": [float(P[j][e]) for e in sets[j]]}
                         for j, x in enumerate(F)]}
    json.dump(out, open(f"{prefix}.placement.json", "w"))
    return out


# ---------------------------------------------------------------- pipeline
def run(genes, prefix, seed=None, bl_genes=None, height="10M", partial=False, q=0.90, cast_tree=None, backend="lowmem"):
    ac = Acct()
    seed = seed if seed is not None else os.path.basename(os.path.dirname(os.path.abspath(genes)))
    res = {"seed": seed}
    with ac.stage("a_new_cast"):
        if cast_tree is None:
            final, out = NC.run(genes, prefix, seed=seed, profile=True, backend=backend)
            res["new_cast"] = {k: out[k] for k in ("pick", "g", "w_mean")}
        else:
            shutil.copy(cast_tree, f"{prefix}.cast.tre")
            final = f"{prefix}.cast.tre"
    cast_nw = open(final).read()
    with ac.stage("b_detector"):
        det = detector(genes)
    res["detector"] = {k: det[k] for k in ("G", "n", "nF", "D1", "D2", "fire")}
    R = None
    if det["fire"]:
        with ac.stage("b_fri"):
            R = fri(genes, cast_nw, seed, bl_genes)
        open(f"{prefix}.pipe.tre", "w").write(R["tree"] + "\n")
        res["fri"] = {"flagged": len(R["F"]), "bl_used": R["bl_used"]}
        if partial:
            with ac.stage("c_partial"):
                p = partial_output(R, seed, height, q, prefix)
            res["partial"] = {"cell": p["cell"], "n_edges": p["n_edges"],
                              "mean_set_size": float(np.mean([f["set_size"] for f in p["fragments"]]))}
    else:
        shutil.copyfile(final, f"{prefix}.pipe.tre")
    res["fired"] = bool(det["fire"])
    res["cpu"] = dict(ac.rows)
    res["cpu"]["total_in_stages"] = sum(ac.rows.values())
    res["cpu"]["startup_before_main"] = ac.t0
    res["cpu"]["new_cast_stages"] = None
    if os.path.exists(f"{prefix}.profile.json"):
        res["cpu"]["new_cast_stages"] = {r["stage"]: r["self_cpu"] + r["child_cpu"] for r in json.load(open(f"{prefix}.profile.json"))}
    json.dump(res, open(f"{prefix}.pipe.json", "w"), indent=1)
    return f"{prefix}.pipe.tre", res, R


def main(argv):
    args, opt = list(argv), {}
    for flag in ("--seed", "--bl-genes", "--height", "--q", "--cast-tree", "--backend"):
        if flag in args:
            k = args.index(flag)
            opt[flag] = args[k + 1]
            del args[k:k + 2]
    partial = "--partial" in args
    args = [a for a in args if a != "--partial"]
    if len(args) != 2 or any(a.startswith("--") for a in args):
        sys.exit(__doc__)
    final, res, _ = run(args[0], args[1], seed=opt.get("--seed"), bl_genes=opt.get("--bl-genes"),
                        height=opt.get("--height", "10M"), partial=partial, q=float(opt.get("--q", 0.90)),
                        cast_tree=opt.get("--cast-tree"), backend=opt.get("--backend", "lowmem"))
    print(final)


if __name__ == "__main__":
    main(sys.argv[1:])
