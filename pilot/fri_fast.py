"""fri_fast (2026-12-14): drop-in replacement of castpipe.fri with the same output (same arithmetic, same tie-breaks).
Profile of castpipe.fri on a held-out f75 set (cProfile, 4.4 s): about 60% of the time is dendropy parsing of 401 Newick
strings (200 gene lines + 200 source trees + the CAST tree), about 28% is screen_FBL.patristic (np.ix_ overhead); the P3 scoring
(screen_FRI.p3_fast) is small. Changes: (1) a small regex Newick parser (strings with quotes or comments fall back to dendropy)
giving the same node masks and branch lengths; (2) patristic with broadcast indexing instead of np.ix_ (the same float
additions in the same order, so D is bit-identical). P3 scoring, order keys and tree building are the originals."""
import re, random
import numpy as np
from screen_FBL import dtree, node_masks as _node_masks, patristic as _patristic, lab2idx, pc

_TOK = re.compile(r"[(),;]|:[^(),;:]*|[^(),;:\s][^(),;:]*")


class PT:
    __slots__ = ("kids", "lab", "ln")   # nodes in postorder, root last; kids[i] child indices, lab[i] leaf label, ln[i] length


def parse(s):
    """None if the string needs the general parser."""
    if "'" in s or "[" in s or '"' in s:
        return None
    kids, lab, ln, stack = [], [], [], []
    last, prev = None, ""
    for t in _TOK.findall(s):
        c = t[0]
        if c == "(":
            stack.append([]); prev = "("
        elif c == ")":
            kids.append(stack.pop()); lab.append(None); ln.append(None)
            last = len(kids) - 1
            if stack:
                stack[-1].append(last)
            prev = ")"
        elif c == ";":
            break
        elif c == ":":
            ln[last] = float(t[1:])
            prev = ":"
        elif c == ",":
            prev = ","
        else:
            if prev == ")":          # internal node label: ignored
                prev = "label"
                continue
            kids.append([]); lab.append(t.strip()); ln.append(None)
            last = len(kids) - 1
            if stack:
                stack[-1].append(last)
            prev = "label"
    p = PT(); p.kids, p.lab, p.ln = kids, lab, ln
    return p


def ptree(s):
    return parse(s) or dtree(s)


def node_masks(t, idx):
    if not isinstance(t, PT):
        return _node_masks(t, idx)
    m = [0] * len(t.kids)
    out = []
    last = len(m) - 1
    for i, ch in enumerate(t.kids):
        if t.lab[i] is not None:
            m[i] = 1 << lab2idx(t.lab[i], idx)
        else:
            v = 0
            for c in ch:
                v |= m[c]
            m[i] = v
        if i != last:
            out.append(m[i])
    return out, m[last]


def rclades(newick, idx, r0):
    masks, full = node_masks(ptree(newick), idx)
    rb = 1 << r0
    return {m if not m & rb else full ^ m for m in masks} - {0}


def patristic(t, idx, n):
    if not isinstance(t, PT):
        return _patristic(t, idx, n)
    D = np.zeros((n, n))
    NL = [None] * len(t.kids)
    ND = [None] * len(t.kids)
    for i, ch in enumerate(t.kids):
        if t.lab[i] is not None:
            NL[i], ND[i] = np.array([lab2idx(t.lab[i], idx)]), np.zeros(1)
            continue
        L, d = [], []
        for c in ch:
            e = t.ln[c] or 0.0
            ci, cd = NL[c], ND[c] + e
            for pi, pd in zip(L, d):
                s = pd[:, None] + cd[None, :]
                D[pi[:, None], ci[None, :]] = s
                D[ci[:, None], pi[None, :]] = s.T
            L.append(ci); d.append(cd)
        NL[i], ND[i] = np.concatenate(L), np.concatenate(d)
    return D


def fri(genes, cast_nw, name, bl_genes=None):
    import screen_FRI as FR
    from screen_FBL import splits_restricted, restrict
    from screen_FPL import Backbone, pick, build_tree
    from castpipe import THRESH, TOK, to_newick
    lines = [l.strip() for l in open(genes) if l.strip()]
    labs = sorted(set().union(*[frozenset(TOK.findall(l)) for l in lines]))
    idx = {x: i for i, x in enumerate(labs)}
    n, G = len(labs), len(lines)
    gsets, gmasks = [], []
    for l in lines:
        mg, Lg = node_masks(ptree(l), idx)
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
        cand = [ptree(s) for s in src[:G]]
        ok = len(src) >= G
        if ok:
            for g in range(G):
                ms, _ = node_masks(cand[g], idx)
                if splits_restricted(ms, gsets[g]) != splits_restricted(gmasks[g], gsets[g]):
                    ok = False
                    break
        srcT = cand if ok else FR.matched_sources(lines, src, idx)   # fallback = original (dendropy) path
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
