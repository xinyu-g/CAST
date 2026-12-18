"""castlib: the tree and placement helpers used by the castpipe* pipeline.

Collected unchanged from the experiment scripts screen_FBL.py, screen_FPL.py and screen_FRI.py so that the pipeline
(castpipe, castpipe4, castpipe7f and the modules that import them) no longer imports those scripts. The code is the same
except gene_split_set, which counts bits with int.bit_count (same result as the popcount of the original).
"""
import numpy as np
import dendropy


# ---------- Newick, clade masks, patristic distances ----------
pc = lambda m: bin(m).count("1")


def lab2idx(lab, idx):
    lab = lab.strip()
    return idx[f"t{int(lab):03d}"] if lab.isdigit() else idx[lab]


def dtree(newick):
    return dendropy.Tree.get(data=newick, schema="newick", preserve_underscores=True, rooting="force-unrooted")


def node_masks(t, idx):
    """Leaf-set masks of every non-seed node (seed-rooted), and the full mask."""
    out = []
    for nd in t.postorder_node_iter():
        nd._m = (1 << lab2idx(nd.taxon.label, idx)) if nd.is_leaf() else sum(c._m for c in nd.child_node_iter())
        if nd.parent_node is not None:
            out.append(nd._m)
    return out, t.seed_node._m


def splits_restricted(masks, keep):
    lo = keep & -keep
    s = set()
    for m in masks:
        m &= keep
        if m and m != keep:
            s.add(m if not m & lo else keep ^ m)
    return s


def rclades(newick, idx, r0):
    """Clades of the tree rooted at leaf r0 (side of each edge without r0), leaves and top clade included."""
    masks, full = node_masks(dtree(newick), idx)
    rb = 1 << r0
    return {m if not m & rb else full ^ m for m in masks} - {0}


def patristic(t, idx, n):
    D = np.zeros((n, n))
    for nd in t.postorder_node_iter():
        if nd.is_leaf():
            nd._l, nd._d = [lab2idx(nd.taxon.label, idx)], np.zeros(1)
            continue
        L, d = [], []
        for c in nd.child_node_iter():
            e = c.edge.length or 0.0
            ci, cd = np.array(c._l), c._d + e
            for pi, pd in zip(L, d):
                D[np.ix_(pi, ci)] = pd[:, None] + cd[None, :]
                D[np.ix_(ci, pi)] = (pd[:, None] + cd[None, :]).T
            L.append(ci); d.append(cd)
        nd._l, nd._d = list(np.concatenate(L)), np.concatenate(d)
    return D


def restrict(C, keep):
    return {c & keep for c in C} - {0}


def attach_edge(C, x, Bm):
    """Backbone clade (B-mask) of the edge x attaches to, given the full r0-rooted clade set C of a tree."""
    xb = 1 << x
    anc = sorted((c for c in C if c & xb and c & Bm), key=pc)
    return anc[0] & Bm



# ---------- backbone structure and placement ----------
class Backbone:
    def __init__(self, clades, n):
        self.cl = sorted(clades, key=lambda c: (pc(c), c))
        K = len(self.cl)
        self.K = K
        self.pos = {c: k for k, c in enumerate(self.cl)}
        self.mem = np.array([[(c >> i) & 1 for c in self.cl] for i in range(n)], dtype=bool)  # n x K
        self.sub = np.array([[(a & b) == a for b in self.cl] for a in self.cl], dtype=bool)   # a subset of b
        self.depth = self.sub.sum(1) - 1

    def fit(self, leaves, Dm):
        """OLS branch lengths from distances among leaves (Dm indexed by taxon)."""
        li = np.array(leaves)
        iu, ju = np.triu_indices(len(li), 1)
        A = (self.mem[li[iu]] ^ self.mem[li[ju]]).astype(float)
        y = Dm[li[iu], li[ju]]
        L = np.linalg.lstsq(A, y, rcond=None)[0]
        return np.clip(L, 0, None)

    def nodedist(self, L, leaves):
        """d(lower node of edge k, leaf i) for each k and leaf in leaves: K x len(leaves)."""
        X = self.sub[:, None, :] ^ self.mem[np.array(leaves)][None, :, :]
        return X.astype(float) @ L

    def fm_scores(self, L, leaves, nd, delta, m):
        """Exact per-edge FM least-squares placement score (normalized by number of leaves)."""
        delta = np.asarray(delta, float)
        w = 1.0 / np.maximum(delta, 0.05 * m) ** 2
        r = delta[None, :] - nd
        U = self.mem[np.array(leaves)].T  # K x l
        V = ~U
        WU, WV = (w * U).sum(1), (w * V).sum(1)
        with np.errstate(invalid="ignore", divide="ignore"):
            ss = (w * U * r).sum(1) / WU
            tt = (w * V * r).sum(1) / WV
        eU, eV = WU == 0, WV == 0
        ss = np.where(eU, tt, ss); tt = np.where(eV, ss, tt)
        WU = np.where(eU, 1e-9, WU); WV = np.where(eV, 1e-9, WV)
        const = (w * U * (r - ss[:, None]) ** 2).sum(1) + (w * V * (r - tt[:, None]) ** 2).sum(1)
        Le = L
        W = WU + WV
        cands = [(ss, tt)]
        s = (WU * ss + WV * tt) / W; cands.append((s, s))
        s = (WU * ss + WV * (tt + 2 * Le)) / W; cands.append((s, s - 2 * Le))
        s = (WU * ss - WV * tt) / W; cands.append((s, -s))
        cands.append((np.zeros_like(ss), np.zeros_like(ss)))
        cands.append((Le.copy(), -Le))
        best = np.full(self.K, np.inf)
        for s, t in cands:
            tol = 1e-12 * (1 + np.abs(s) + np.abs(t) + Le)
            feas = (s - t >= -tol) & (s - t <= 2 * Le + tol) & (s + t >= -tol)
            obj = WU * (s - ss) ** 2 + WV * (t - tt) ** 2
            best = np.where(feas & (obj < best), obj, best)
        return (const + best) / len(leaves)

    def edge_dist(self, a, b):
        if a == b:
            return 0
        ka, kb = self.pos[a], self.pos[b]
        if self.sub[ka, kb]:
            return int(self.depth[ka] - self.depth[kb])
        if self.sub[kb, ka]:
            return int(self.depth[kb] - self.depth[ka])
        u = a | b
        w = min((c for c in self.cl if c & u == u), key=pc)
        return int(self.depth[ka] + self.depth[kb] - 2 * self.depth[self.pos[w]] - 1)

    def nearest(self, t):
        return min(self.cl, key=lambda c: (pc(c ^ t), pc(c), c))



def pick(scores, rng, larger=False):
    s = np.asarray(scores, float)
    if larger:
        s = -s
    b = s.min()
    tied = np.flatnonzero(s <= b + 1e-9 * (1 + abs(b)))
    return int(tied[0]) if len(tied) == 1 else int(rng.choice(list(tied)))


def gene_split_set(masks, K, rg):
    out = set()
    k = K.bit_count()
    for mm in masks:
        mm &= K
        if (mm >> rg) & 1:
            mm = K ^ mm
        if 2 <= mm.bit_count() <= k - 2:
            out.add(mm)
    return out


def build_tree(bb, place, order_key, F, Bm_nr):
    """Insert taxa on predicted backbone edges as caterpillars (report-only nRF)."""
    aug = {c: c for c in bb.cl}
    groups = {}
    for x in F:
        if place[x] is not None:
            groups.setdefault(place[x], []).append(x)
    extra = set()
    for c, xs in groups.items():
        xs.sort(key=lambda x: order_key(x, c))
        allm = sum(1 << x for x in xs)
        for a in bb.cl:
            if a != c and a & c == c:
                aug[a] |= allm
    for c, xs in groups.items():
        cur = aug[c]
        for x in xs:
            cur |= 1 << x
            extra.add(cur)
    C = set(aug.values()) | extra | {1 << x for x in F}
    return C



# ---------- P3 scores and source matching ----------
def p3_fast(bb, x, genes, gsets, gmasks, Bm, Sub, Strict):
    """Same scores as p3_slow. Inserting x on edge k turns clade a into a | x iff a strictly contains c_k and adds
    c_k | x, so the split from a is v1(a) = canon(a & K | x) iff c_k is a subset of a (the added clade is v1(c_k)),
    and v0(a) = canon(a & K) iff c_k is not a strict subset of a. Sub[k, j] = c_k subset of a_j."""
    sc = np.zeros(bb.K)
    xb = 1 << x
    for g in genes:
        Kg = (gsets[g] & Bm) | xb
        rg = (Kg & -Kg).bit_length() - 1
        Gs = gene_split_set(gmasks[g], Kg, rg)
        if not Gs:
            continue
        kk = Kg.bit_count()
        p0, p1 = {}, {}
        for j, a in enumerate(bb.cl):
            b = a & Kg
            for P, mm in ((p0, b), (p1, b | xb)):
                if (mm >> rg) & 1:
                    mm = Kg ^ mm
                if 2 <= mm.bit_count() <= kk - 2 and mm in Gs:
                    P.setdefault(mm, []).append(j)
        for v in set(p0) | set(p1):
            act = np.zeros(bb.K, bool)
            if v in p0:
                act |= ~Strict[:, p0[v]].all(1)
            if v in p1:
                act |= Sub[:, p1[v]].any(1)
            sc += act
    return sc




def matched_sources(lines, src, taxa_idx):
    """Sequential matching for data sets that dropped genes with fewer than 4 taxa."""
    srcT = [dtree(s) for s in src]
    for t in srcT:  # deviation (2026-12-11, after the first run crashed): clade designs prune absent taxa
        keep = [l.taxon.label for l in t.leaf_node_iter()
                if (f"t{int(l.taxon.label):03d}" if l.taxon.label.strip().isdigit() else l.taxon.label) in taxa_idx]
        t.retain_taxa_with_labels(keep, suppress_unifurcations=True)
    srcM = [node_masks(t, taxa_idx)[0] for t in srcT]
    out, j = [], 0
    for l in lines:
        mg, Lg = node_masks(dtree(l), taxa_idx)
        want = splits_restricted(mg, Lg)
        hit = None
        for k in range(j, len(srcT)):
            if splits_restricted(srcM[k], Lg) == want:
                hit = k
                break
        if hit is None:
            out.append(None)
        else:
            out.append(srcT[hit]); j = hit + 1
    return out
