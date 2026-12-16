"""castpipe7f (2026-12-15): castpipe7 with the same output tree, byte for byte, in less CPU. Gene trees only. castpipe4/5/6/7, fri_fast and the screen_* modules are imported, not edited.
Same decision rule as castpipe7 (G4 -> castpipe4's output, only G6 -> castpipe6's output, neither -> the new CAST tree); same new CAST call (castpipe.NC.run, backend lowmem, or --cast-tree).
Speedups (none changes an arithmetic result or a tie-break; each is checked by comparing castpipe7 and castpipe7f trees on the GATE6 sets):
  1 one read of the gene file and one detector run (castpipe7 runs gate_pre twice, castpipe4.run / castpipe6.run run it again, castpipe6.run runs DISC again);
    G4, the G5 pre-gate, the flagged sets S4 (<= 8 gene lines) and S5 (all flagged) come from the same counts.
  2 one parse of the gene lines, shared by DISC (restricted split sets use the same masks; the canonical side of a split is a bijection applied to both trees, so |A xor B| is unchanged) and FRI.
  3 the sequential source matching (screen_FRI.matched_sources: for 'true' gene trees whose branch-length sources are estimated trees it parses 2 x G trees with dendropy and calls
    splits_restricted G^2/2 times, ~100 s at G = 1000) is replaced by the same search with a vectorised necessary-condition filter (one probe split of the gene must occur among
    the source's masks) followed by the original exact comparison on the surviving candidates in the original order; matched source trees are parsed with dendropy and pruned exactly as the original.
  4 mask-only parse of the source trees for the line-by-line check; full branch-length parse only for the trees whose patristic matrix is needed.
  5 no .sub.* intermediate files.
Any gene file that is not plain Newick (internal labels, quotes, comments, numeric taxon labels) is handed to castpipe7.run unchanged.
SUCCESS RULE (written 2026-12-15 ~18:35 CST, before the identity/CPU test run): castpipe7f succeeds iff (a) its <prefix>.pipe.tre is identical to castpipe7's on every one of the 288 GATE6 fresh sets
(regenerated with screen_GATE6.masks, from scratch, new CAST included), the 12 1000-taxon f-sets and the 18 1000-taxon controls (stored CAST trees), and (b) over the 288 sets
CPU(castpipe7f) / CPU(cast.py) <= 0.55 (castpipe4's GATE3 level). CPU = user+sys of the child, castpipe7, castpipe7f and cast.py run back to back in rotating order on the same set. Reported even if (b) fails.
python castpipe7f.py <genes.tre> <prefix> [--seed NAME] [--bl-genes FILE] [--height H] [--cast-tree FILE]
Writes <prefix>.pipe.tre and <prefix>.pipe.json (same fields as castpipe7)."""
import os, sys, re, json, random, shutil, itertools
_P = os.environ.get("PILOT_DIR", os.path.dirname(os.path.abspath(__file__)))
if _P not in sys.path:
    sys.path.insert(0, _P)
import numpy as np
import castpipe as CP
import fri_fast as FF
import castpipe4 as C4
import castpipe5 as C5
import castpipe6 as C6

CHECK_PAT = None
_PLAIN_BAD = re.compile(r"""['"\[]|\)[^,);:\s]""")        # quotes, comments, internal node labels
_DIGIT_LAB = re.compile(r"(?:^|[(,])\d+(?=[:,)])")


def _plain(lines):
    for l in lines:
        if _PLAIN_BAD.search(l) or _DIGIT_LAB.search(l):
            return False
    return True


# ------------------------------------------------------------------ detector / gates on shared counts
def detector_gates(lines, r4, r5):
    gs = [frozenset(CP.TOK.findall(l)) for l in lines]
    G = len(gs)
    allt = sorted(set().union(*gs)) if gs else []
    cnt = {t: sum(t in g for g in gs) for t in allt}
    F = [t for t in allt if cnt[t] < CP.THRESH * G]
    det = {"G": G, "n": len(allt), "nF": len(F), "taxa": allt}
    if len(F) < 2:
        det.update(D1=None, D2=None, fire=False)
    else:
        gl = {t: {i for i, g in enumerate(gs) if t in g} for t in F}
        J = {}
        for a, b in itertools.combinations(F, 2):
            J[a, b] = J[b, a] = len(gl[a] & gl[b]) / len(gl[a] | gl[b])
        d1 = sum(J[a, b] for a, b in itertools.combinations(F, 2)) / (len(F) * (len(F) - 1) / 2)
        d2 = sum(max(J[a, b] for b in F if b != a) for a in F) / len(F)
        det.update(D1=d1, D2=d2, fire=bool(d1 <= CP.TAU1 and d2 <= CP.TAU2))
    S4 = [t for t in F if cnt[t] <= r4["m0"]]
    S5 = [t for t in F if cnt[t] <= r5["m0"]]
    g4 = bool(det["fire"] and det["nF"] >= r4["nfmin"] and S4)
    g5 = bool(det["fire"] and det["nF"] >= r5["nfmin"] and S5)
    return det, F, S4, S5, g4, g5


# ------------------------------------------------------------------ shared lazy parse of the gene lines
class Genes:
    def __init__(self, lines, labs):
        self.lines, self.labs = lines, labs
        self.idx = {x: i for i, x in enumerate(labs)}
        self.n, self.G = len(labs), len(lines)
        self.m = [None] * self.G                      # (masks, leaf-set mask) per line

    def get(self, g):
        v = self.m[g]
        if v is None:
            v = self.m[g] = _src_masks(self.lines[g], self.idx, True)
        return v

    def all(self):
        return [self.get(g) for g in range(self.G)]


def disc_shared(GN, npairs=C6.NPAIRS, minc=C6.MINCOMMON, seedstr=C6.SEEDSTR):
    """castpipe6.disc on the shared parse (same pairs, same restricted split sets up to a bijection)."""
    G = GN.G
    if G < 2:
        return None, 0
    rng = random.Random(seedstr)
    pairs = [tuple(rng.sample(range(G), 2)) for _ in range(npairs)]
    v = []
    for a, b in pairs:
        (ca, fa), (cb, fb) = GN.get(a), GN.get(b)
        C = fa & fb
        if bin(C).count("1") < minc:
            continue
        low = C & -C
        A, B = C6.splits(ca, C, low), C6.splits(cb, C, low)
        d = len(A) + len(B)
        v.append(len(A ^ B) / d if d else 0.0)
    return (float(np.mean(v)) if v else None), len(v)


# ------------------------------------------------------------------ source matching
_LEN = re.compile(r":[^(),;:]*")
_TOK2 = re.compile(r"[(),;]|[^(),;]+")


def _src_masks(s, idx, root=False):
    """node masks (non-root nodes, as screen_FBL.node_masks) of a Newick string restricted to the taxa in idx (what retain_taxa_with_labels leaves)."""
    kids, bits, stack = [], [], []
    prev = ""
    for t in _TOK2.findall(_LEN.sub("", s)):
        if t == "(":
            stack.append([]); prev = "("
        elif t == ")":
            kids.append(stack.pop()); bits.append(None)
            if stack:
                stack[-1].append(len(kids) - 1)
            prev = ")"
        elif t == ";":
            break
        elif t == ",":
            prev = ","
        else:
            if prev == ")":
                prev = "label"
                continue
            lab = t.strip()
            key = f"t{int(lab):03d}" if lab.isdigit() else lab
            i = idx.get(key)
            kids.append([]); bits.append(0 if i is None else (1 << i))
            if stack:
                stack[-1].append(len(kids) - 1)
            prev = "label"
    m = [0] * len(kids)
    for i, ch in enumerate(kids):
        if bits[i] is not None:
            m[i] = bits[i]
        else:
            v = 0
            for c in ch:
                v |= m[c]
            m[i] = v
    return (m[:-1], m[-1]) if root else m[:-1]


def _words(x, nw):
    return np.frombuffer(x.to_bytes(8 * nw, "little"), dtype=np.uint64)


def matched_hits(srcM, GN, gsets, gmasks, splits_restricted, nprobe=8):
    """screen_FRI.matched_sources with the same result: per gene the index of the matching source (or None), searched sequentially from j.
    Filter: every split wanted by the gene must occur among the source's masks restricted to the gene's taxa (a necessary condition), tested for the
    most balanced splits first (both sides >= 2 taxa, so only masks with >= 2 taxa can realise them) on a shrinking candidate set; the survivors are
    compared exactly, in the original order. Genes with no such split use the original sequential scan."""
    nw = (GN.n + 63) // 64
    K = len(srcM)
    srcI = [[x for x in m if x & (x - 1)] for m in srcM]          # masks with >= 2 taxa
    mx = max((len(m) for m in srcI), default=0)
    Pw = [np.zeros((K, max(mx, 1)), dtype=np.uint64) for _ in range(nw)]
    mask64 = (1 << 64) - 1
    for k, m in enumerate(srcI):
        for q in range(nw):
            Pw[q][k, :len(m)] = np.array([(x >> (64 * q)) & mask64 for x in m], dtype=np.uint64)
    out, j = [], 0
    for g in range(GN.G):
        Lg = gsets[g]
        want = splits_restricted(gmasks[g], Lg)
        hit = None
        kk = bin(Lg).count("1")
        probes = sorted((s for s in want if min(bin(s).count("1"), kk - bin(s).count("1")) >= 2),
                        key=lambda s: (-min(bin(s).count("1"), kk - bin(s).count("1")), s))[:nprobe]
        if probes:
            Lq = [(Lg >> (64 * q)) & mask64 for q in range(nw)]
            cand = None
            for w in probes:
                cw = Lg ^ w
                if cand is None:
                    t = [Pw[q][j:] & np.uint64(Lq[q]) for q in range(nw)]
                else:
                    t = [Pw[q][cand] & np.uint64(Lq[q]) for q in range(nw)]
                e1 = t[0] == np.uint64((w) & mask64)
                e2 = t[0] == np.uint64((cw) & mask64)
                for q in range(1, nw):
                    e1 &= t[q] == np.uint64((w >> (64 * q)) & mask64)
                    e2 &= t[q] == np.uint64((cw >> (64 * q)) & mask64)
                ok = (e1 | e2).any(1)
                cand = (np.nonzero(ok)[0] + j) if cand is None else cand[ok]
                if len(cand) <= 2:
                    break
            for k in cand:
                k = int(k)
                if splits_restricted(srcM[k], Lg) == want:
                    hit = k
                    break
        else:
            for k in range(j, K):
                if splits_restricted(srcM[k], Lg) == want:
                    hit = k
                    break
        out.append(hit)
        if hit is not None:
            j = hit + 1
    return out


def patristic_fast(t, idx, n):
    """fri_fast.patristic with bit-identical output: leaves in DFS order so that every subtree is a slice, in-place distance accumulation in the same order of additions
    (leaf edge, then each ancestor edge, left to right), upper-triangle blocks mirrored by adding exact zeros."""
    if not isinstance(t, FF.PT):
        return FF.patristic(t, idx, n)
    m = len(t.kids)
    lo, hi = [0] * m, [0] * m
    ti = []
    for i, ch in enumerate(t.kids):
        if t.lab[i] is not None:
            lo[i] = len(ti); ti.append(FF.lab2idx(t.lab[i], idx)); hi[i] = len(ti)
        else:
            lo[i], hi[i] = lo[ch[0]], hi[ch[-1]]
    nl = len(ti)
    if len(set(ti)) != nl:
        return FF.patristic(t, idx, n)
    U = np.zeros((nl, nl))
    acc = np.zeros(nl)
    for i, ch in enumerate(t.kids):
        if t.lab[i] is not None:
            continue
        for c in ch:
            e = t.ln[c] or 0.0
            acc[lo[c]:hi[c]] += e
        for a in range(len(ch)):
            ia = acc[lo[ch[a]]:hi[ch[a]]][:, None]
            for b in range(a + 1, len(ch)):
                U[lo[ch[a]]:hi[ch[a]], lo[ch[b]]:hi[ch[b]]] = ia + acc[lo[ch[b]]:hi[ch[b]]][None, :]
    P = U + U.T
    D = np.zeros((n, n))
    ta = np.array(ti)
    D[ta[:, None], ta[None, :]] = P
    return D


# ------------------------------------------------------------------ FRI (castpipe4.fri4 on the shared parse)
def _gene_split_set(masks, K, rg):
    """screen_FPL.gene_split_set with int.bit_count (same set)."""
    out = set()
    k = K.bit_count()
    for mm in masks:
        mm &= K
        if (mm >> rg) & 1:
            mm = K ^ mm
        if 2 <= mm.bit_count() <= k - 2:
            out.add(mm)
    return out


def fri4f(GN, cast_nw, name, bl_genes=None, F_sel=None):
    import screen_FRI as FR
    import screen_FPL as FPL
    FR.gene_split_set = FPL.gene_split_set = _gene_split_set          # process-local; the files are untouched
    from screen_FBL import splits_restricted, restrict, attach_edge, dtree
    from screen_FPL import Backbone, pick, build_tree
    labs, idx, n, G = GN.labs, GN.idx, GN.n, GN.G
    gm = GN.all()
    gsets = [Lg for _, Lg in gm]
    gmasks = [mg for mg, _ in gm]
    cnt = np.array([sum((L >> i) & 1 for L in gsets) for i in range(n)])
    F = [i for i in range(n) if cnt[i] < CP.THRESH * G] if F_sel is None else [idx[t] for t in F_sel]
    full = (1 << n) - 1
    Fm = sum(1 << x for x in F)
    Bm = full ^ Fm
    r0 = (Bm & -Bm).bit_length() - 1
    Bm_nr = Bm & ~(1 << r0)
    C = FF.rclades(cast_nw, idx, r0)
    Bl = [i for i in range(n) if (Bm >> i) & 1]
    bb = Backbone(restrict(C, Bm_nr), n)
    Sub = bb.sub
    Strict = Sub & ~np.eye(bb.K, dtype=bool)
    genes_of = {x: [g for g in range(G) if (gsets[g] >> x) & 1] for x in F}
    sc = np.zeros((len(F), bb.K))
    place_fri, fi_i = {}, np.zeros(len(F), int)
    cast_i = np.full(len(F), -1)
    for j, x in enumerate(F):
        sc[j] = FR.p3_fast(bb, x, genes_of[x], gsets, gmasks, Bm, Sub, Strict)
        k = pick(sc[j], random.Random(f"fpl-{name}-P3-cast-{x}"), larger=True)
        place_fri[x], fi_i[j] = bb.cl[k], k
        try:
            cast_i[j] = bb.pos.get(attach_edge(C, x, Bm_nr), -1)
        except Exception:
            cast_i[j] = -1
    getT = None
    if bl_genes:
        src = [l for l in open(bl_genes) if l.strip()]
        srcM = [_src_masks(s, idx) for s in src]
        ok = len(src) >= G
        if ok:
            for g in range(G):
                if splits_restricted(srcM[g], gsets[g]) != splits_restricted(gmasks[g], gsets[g]):
                    ok = False
                    break
        cache_t = {}
        if ok:
            def getT(g):
                t = cache_t.get(g)
                if t is None:
                    t = cache_t[g] = FF.ptree(src[g])
                return t
        else:
            hits = matched_hits(srcM, GN, gsets, gmasks, splits_restricted)

            def getT(g):
                h = hits[g]
                if h is None:
                    return None
                t = cache_t.get(g)
                if t is None:
                    t = dtree(src[h])
                    keep = [l.taxon.label for l in t.leaf_node_iter()
                            if (f"t{int(l.taxon.label):03d}" if l.taxon.label.strip().isdigit() else l.taxon.label) in idx]
                    t.retain_taxa_with_labels(keep, suppress_unifurcations=True)
                    cache_t[g] = t
                return t
    Pg = {}
    if getT is not None:
        tri = {}
        for x in F:
            for g in genes_of[x]:
                if g not in Pg:
                    tg = getT(g)
                    if tg is not None:
                        D = patristic_fast(tg, idx, n) if CHECK_PAT is None else CHECK_PAT(tg, idx, n)
                        pres = [i for i in range(n) if (gsets[g] >> i) & 1]
                        sub = D[np.ix_(pres, pres)]
                        k = len(pres)
                        if k not in tri:
                            tri[k] = np.triu_indices(k, 1)
                        Pg[g] = (D, sub[tri[k]].mean())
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
    return {"taxa": labs, "F": F, "r0": r0, "bb": bb, "sc": sc, "fi_i": fi_i, "cast_i": cast_i,
            "M": np.array([len(genes_of[x]) for x in F]), "n": n, "G": G, "C": C, "Bm_nr": Bm_nr,
            "idx": idx, "gsets": gsets, "gmasks": gmasks, "Fall": F, "okey": okey, "place_fri": place_fri, "build_tree": build_tree}


def run(genes, prefix, seed=None, bl_genes=None, height="10M", cast_tree=None):
    seed = seed if seed is not None else os.path.basename(os.path.dirname(os.path.abspath(genes)))
    lines = [l.strip() for l in open(genes) if l.strip()]
    if not _plain(lines):
        import castpipe7 as C7
        return C7.run(genes, prefix, seed=seed, bl_genes=bl_genes, height=height, cast_tree=cast_tree)
    ac = CP.Acct()
    with ac.stage("a_new_cast"):
        if cast_tree is None:
            final, out = CP.NC.run(genes, prefix, seed=seed, profile=True, backend="lowmem")
        else:
            shutil.copy(cast_tree, f"{prefix}.cast.tre")
            final = f"{prefix}.cast.tre"
    cast_nw = open(final).read()
    res = {"seed": seed}
    with ac.stage("b_gate"):
        det, F, S4, S5, g4, g5 = detector_gates(lines, C4.RULE, C5.RULE)
        GN = Genes(lines, det["taxa"])
        d, npu = disc_shared(GN)
        g6 = g5 and d is not None and d <= C6.TAU
    res.update({"g4": g4, "g5pre": g5, "g6": g6, "disc": d, "npairs": npu, "tau": C6.TAU})
    tree, res["nswitch"] = cast_nw.strip(), 0
    if g4 or g6:
        a0 = CP.cpu()
        Ssel = S4 if g4 else S5
        full = len(Ssel) == len(F)
        R = fri4f(GN, cast_nw, seed, bl_genes, F_sel=None if full else Ssel)
        if g4:
            tt, nk = C4.hybrid_p3(R, C4.RULE["thr"])
            thr_acc = C4.RULE["dthr"]
        else:
            tt, nk = C5.hybrid_k(R, C5.RULE["kappa"], C5.RULE["mref"])
            thr_acc = C5.RULE["d0"]
        a = C4.agree_scores(R, [cast_nw, tt])
        res["dS_h"] = float(a[1] - a[0])
        if res["dS_h"] > thr_acc:
            tree = tt.strip()
            res["nswitch"] = len(R["F"]) - nk
        res["branch"] = "cp4" if g4 else "cp6"
        res["sub_cpu"] = {"b_fri": CP.cpu() - a0}
    else:
        res["branch"] = "cast"
    open(f"{prefix}.pipe.tre", "w").write(tree.strip() + "\n")
    res["fired"] = res["nswitch"] > 0
    res["cpu"] = dict(ac.rows)
    json.dump(res, open(f"{prefix}.pipe.json", "w"))
    return f"{prefix}.pipe.tre", res


def main(argv):
    args, opt = list(argv), {}
    for flag in ("--seed", "--bl-genes", "--height", "--cast-tree"):
        if flag in args:
            k = args.index(flag)
            opt[flag] = args[k + 1]
            del args[k:k + 2]
    if len(args) != 2:
        sys.exit(__doc__)
    print(run(args[0], args[1], seed=opt.get("--seed"), bl_genes=opt.get("--bl-genes"), height=opt.get("--height", "10M"), cast_tree=opt.get("--cast-tree"))[0])


if __name__ == "__main__":
    main(sys.argv[1:])
