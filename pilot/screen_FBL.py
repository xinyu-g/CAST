"""T0 for angle 4 of research/angles_report_2026-12-09.md (2026-12-11): gene-tree branch lengths as the signal that
orders fragmentary taxa attached to the same backbone edge, plus an oracle ceiling for the arrangement step. Laptop only.

Background, and what was fixed with knowledge of which results
  The angles report (section 0, fragsplit/fragplace) found that with the fragmentary taxa pruned, CAST's backbone nRF on
  njm_frag is 0.116/0.134/0.143 (est, f25/f50/f75) against full nRF 0.29/0.50/0.76, and that 60-78% of fragmentary
  taxa land on the correct backbone edge one by one. edge_frag.py found that edges no gene supports are 61-76% of CAST's
  losses. Fragmentary taxa that never share a gene cannot be ordered by gene-tree topologies. The report's hypothesis is
  that branch lengths in the source gene trees locate where on its backbone edge a fragmentary taxon attaches.
  The test statistic and the thresholds 70% (10M est) and 60% (500K est) are the report's, written 2026-12-09 before any
  branch-length result. The adaptations below and the ceiling criterion were written on 2026-12-11 with knowledge of
  the report, edge_frag.txt and the screen_PG_T1 frag rows (PGsw is switched off on all 40 frag datasets there and
  equals CAST-SP up to Newick rotation). No branch-length ordering result and no oracle result was seen before this
  docstring was written. The criteria below are not to be changed after the run.

Data
  120 datasets data/full/njm_frag/<ils>_<rep>_<gt>_f<25|50|75> (101 taxa, 200 genes; 10M and 500K tree heights, reps
  1-10, est and true gene trees). njm_fragmentary.py made genes.tre from the first 200 trees of
  downloads/simdata/njmerge_full/gene-trees/100tax-3000gen-<ils>/<rep>/{fasttree-exon.tre (est), true-genes.tre (true)}
  with taxon k renamed t%03d, pruned to each gene's presence set and stripped of branch lengths. Line g of genes.tre is
  source tree g whenever every gene keeps at least 4 taxa. The script checks this per dataset before any result: 200
  lines, and the source tree g restricted to the taxa of line g has the same splits as line g. One failed check stops the
  run with verdict BLOCKED. The fragmentary set is taken as the taxa present in at most 5 genes and is checked against
  the seeded draw of njm_fragmentary.frag_presence (first rng.sample call).

T0 statistic (the report's, with the adaptations listed next)
  B = backbone (non-fragmentary taxa). For each fragmentary taxon x, its true backbone edge X|Y is the edge of the true
  tree restricted to B that x attaches to in the true tree restricted to B + {x}. For every unordered pair x, z of
  fragmentary taxa with the same true edge X|Y, the truth is which of the two attaches nearer X in the true tree
  restricted to B + {x, z}. Pairs that form a cherry there have no order and are excluded (counted separately).
  Score s(x) = median over the genes g that contain x of
      (mean patristic distance in source tree g from x to X-side backbone taxa present in g
       - mean patristic distance from x to Y-side backbone taxa present in g) / norm_g.
  The prediction is "x nearer X" when s(x) < s(z). Accuracy = share of pairs predicted correctly.
  Adaptations where the report is underspecified (fixed before the run)
    A1 norm_g = mean patristic distance over all pairs of taxa present in gene g (removes per-gene rate scale).
    A2 X and Y contain backbone taxa only. Other fragmentary taxa in gene g are ignored.
    A3 A gene with no X-side or no Y-side backbone taxon present is skipped for x. A taxon with no usable gene, and a
       pair with s(x) = s(z), counts as 0.5 correct.
    A4 X is the side not containing the reference taxon r0 (lowest-indexed backbone taxon). The orientation does not
       affect accuracy because the order statement is symmetric.
    A5 Accuracy is pooled over all eligible pairs of the 30 datasets of a (tree height, gene-tree kind) cell, over
       f25, f50 and f75 together. Per-f values are reported but do not enter the criteria.
    A6 The truth uses the true species tree only. Placement of x onto its backbone edge is taken as given (oracle
       placement), as in the report. The statistic therefore measures ordering only.

Pre-registered criteria (est gene trees decide; true gene trees are report only)
  G1  pooled pairwise accuracy at 10M est >= 0.70
  G2  pooled pairwise accuracy at 500K est >= 0.60
  VERDICT GO if G1 and G2 pass, otherwise NO-GO.
  C1  (secondary, decides whether the lever is worth building even after GO) the arrangement-oracle gain for CAST,
      mean nRF(CAST) - nRF(oracle-A), pooled over both tree heights on est gene trees, is >= 0.03 at f50 and at f75.
  Pursue the lever only if VERDICT = GO and C1 passes.

Oracle ceiling (report only except C1)
  Trees: CAST (official pick, row.json cast_pick, m.<pick>.bestTree.newick) and CAST-SP (m.cast_sp). PGsw trees are
  not stored for frag; on frag PGsw is switched off and is stock Asteroid from rotations of the SP-tree, identical in
  topology to CAST-SP on 28 of 40 screen_PG_T1 frag datasets. CAST-SP stands in for PGsw.
  Backbone = the tree restricted to B, kept fixed. Fragmentary taxa are inserted one at a time, sorted by label, at the
  allowed position that maximizes the number of clades (rooted at r0) shared with the true tree restricted to the taxa
  inserted so far, ties to the first position in preorder. Then each fragmentary taxon is removed and re-inserted the
  same way, in passes, until a pass changes nothing (at most 10 passes). The true tree is used only for the positions
  of fragmentary taxa.
    oracle-A (arrangement only): x may go only onto the backbone edge that the method's own tree gives it (the tree
      restricted to B + {x}); the oracle chooses where along that edge and how co-attached taxa nest. This is the
      ceiling of a perfect arrangement step.
    oracle-B (placement and arrangement): x may go anywhere.
  The oracle trees are achievable trees found greedily, so each ceiling is a lower bound on the exact ceiling. A self
  check runs both oracles on the true tree and requires nRF 0.

Output: results/full/screen_FBL.{json,txt}. Temporary files: $FBL_TMP (default $TMPDIR/cast_fbl).
  python screen_FBL.py [workers<=2]      (os.nice(19); laptop only)
"""
import glob, json, os, random, sys, time
from multiprocessing import Pool
import numpy as np
import dendropy

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.dirname(HERE)
SRC = f"{PROJ}/downloads/simdata/njmerge_full/gene-trees"
FILES = {"est": "fasttree-exon.tre", "true": "true-genes.tre"}
NGENES, M = 200, 5
TMP = os.environ.get("FBL_TMP", os.path.join(os.environ.get("TMPDIR", "/tmp"), "cast_fbl"))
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


def nrf_clades(A, B, n):
    nt = lambda S: {c for c in S if 2 <= pc(c) <= n - 2}
    a, b = nt(A), nt(B)
    return len(a ^ b) / (2 * (n - 3))


def restrict(C, keep):
    return {c & keep for c in C} - {0}


def attach_edge(C, x, Bm):
    """Backbone clade (B-mask) of the edge x attaches to, given the full r0-rooted clade set C of a tree."""
    xb = 1 << x
    anc = sorted((c for c in C if c & xb and c & Bm), key=pc)
    return anc[0] & Bm


# ---------- explicit r0-rooted tree for the oracle ----------
class RT:
    def __init__(self, clades):
        cl = sorted(clades, key=pc, reverse=True)
        self.par, self.ch, self.m, self.leaf = {}, {}, {}, {}
        for i, c in enumerate(cl):
            self.m[i], self.ch[i] = c, []
            if pc(c) == 1:
                self.leaf[c.bit_length() - 1] = i
            par = None
            for j in range(i - 1, -1, -1):
                if cl[j] & c == c:
                    par = j
                    break
            self.par[i] = par
            if par is not None:
                self.ch[par].append(i)
        self.top, self.nid = 0, len(cl)

    def ancestors(self, v):
        v = self.par[v]
        while v is not None:
            yield v
            v = self.par[v]

    def insert(self, x, v):
        w, l = self.nid, self.nid + 1
        self.nid += 2
        p = self.par[v]
        self.par[w], self.ch[w], self.m[w] = p, [v, l], self.m[v] | (1 << x)
        self.par[l], self.ch[l], self.m[l] = w, [], 1 << x
        self.leaf[x] = l
        self.par[v] = w
        if p is None:
            self.top = w
        else:
            self.ch[p][self.ch[p].index(v)] = w
            for a in self.ancestors(w):
                self.m[a] |= 1 << x

    def remove(self, x):
        l = self.leaf.pop(x)
        p = self.par[l]
        s = [c for c in self.ch[p] if c != l][0]
        g = self.par[p]
        self.par[s] = g
        if g is None:
            self.top = s
        else:
            self.ch[g][self.ch[g].index(p)] = s
            for a in self.ancestors(s):
                self.m[a] &= ~(1 << x)
        for k in (l, p):
            del self.par[k], self.ch[k], self.m[k]

    def preorder(self):
        st = [self.top]
        while st:
            v = st.pop()
            yield v
            st.extend(reversed(self.ch[v]))

    def clades(self):
        return set(self.m.values())

    def best_insert(self, x, Ttrue, Bm, allowed_edge=None):
        xb = 1 << x
        K = self.m[self.top] | xb
        Tt = restrict(Ttrue, K)
        best, bv = None, None
        acc, eff = {}, {}
        for v in self.preorder():
            p = self.par[v]
            c = self.m[v]
            if p is None:
                acc[v], eff[v] = 0, c & Bm
            else:
                cp = self.m[p]
                acc[v] = acc[p] + ((cp | xb) in Tt) - (cp in Tt)
                eff[v] = (c & Bm) or eff[p]
            if allowed_edge is not None and eff[v] != allowed_edge:
                continue
            sc = acc[v] + ((c | xb) in Tt)
            if best is None or sc > best:
                best, bv = sc, v
        return bv

    def score(self, Ttrue):
        Tt = restrict(Ttrue, self.m[self.top])
        return len(self.clades() & Tt)


def oracle(C_method, Ttrue, F, Bm, constrained):
    """Backbone of the method's tree fixed; fragmentary taxa placed greedily against the true tree."""
    edge = {x: attach_edge(C_method, x, Bm) for x in F} if constrained else {x: None for x in F}
    t = RT(restrict(C_method, Bm))
    for x in F:
        t.insert(x, t.best_insert(x, Ttrue, Bm, edge[x]))
    passes = 0
    for passes in range(1, 11):
        before = t.clades()
        for x in F:
            t.remove(x)
            t.insert(x, t.best_insert(x, Ttrue, Bm, edge[x]))
        if t.clades() == before:
            break
    return t.clades(), passes


# ---------- per dataset ----------
def run_one(d):
    t0 = time.time()
    name = os.path.basename(d)
    ils, rep, gt, fc = name.split("_")
    f = int(fc[1:]) / 100
    taxa = open(f"{d}/m.D.csv").readline().strip().split(",")[1:]
    n, idx = len(taxa), {x: i for i, x in enumerate(taxa)}
    lines = [l.strip() for l in open(f"{d}/genes.tre") if l.strip()]
    src = [l for l in open(f"{SRC}/100tax-3000gen-{ils}/{int(rep):02d}/{FILES[gt]}") if l.strip()][:NGENES]
    row = {"run": name, "ils": ils, "gt": gt, "f": fc}
    # correspondence check
    if len(lines) != NGENES or len(src) != NGENES:
        row["blocked"] = f"line counts genes.tre {len(lines)} source {len(src)}"
        return row
    gsets, srcT, bad = [], [], []
    for g in range(NGENES):
        mg, Lg = node_masks(dtree(lines[g]), idx)
        st = dtree(src[g])
        ms, _ = node_masks(st, idx)
        if splits_restricted(ms, Lg) != splits_restricted(mg, Lg):
            bad.append(g)
        gsets.append(Lg); srcT.append(st)
    if bad:
        row["blocked"] = f"genes whose topology does not match the source: {bad[:10]} ({len(bad)})"
        return row
    cnt = np.array([sum((L >> i) & 1 for L in gsets) for i in range(n)])
    F = [i for i in range(n) if cnt[i] <= M]
    frng = random.Random(f"njm-frag-{ils}-{int(rep)}-{gt}-{f}")
    drawn = sorted(idx[t] for t in frng.sample(sorted(taxa), round(f * n)))
    row["frag_check"] = drawn == F
    if not row["frag_check"]:
        row["blocked"] = f"fragmentary set differs from the seeded draw ({len(F)} vs {len(drawn)})"
        return row
    Fm = sum(1 << x for x in F)
    full = (1 << n) - 1
    Bm = full ^ Fm
    r0 = (Bm & -Bm).bit_length() - 1
    Bm_nr = Bm & ~(1 << r0)  # backbone without r0 (clades never contain r0)
    T = rclades(open(f"{d}/species.tre").read(), idx, r0)

    # T0: pairwise side order
    Dg = {}
    edge_true = {x: attach_edge(T, x, Bm_nr) for x in F}
    sc = {}
    for x in F:
        vals = []
        for g in range(NGENES):
            if not (gsets[g] >> x) & 1:
                continue
            if g not in Dg:
                D = patristic(srcT[g], idx, n)
                pres = [i for i in range(n) if (gsets[g] >> i) & 1]
                sub = D[np.ix_(pres, pres)]
                Dg[g] = (D, sub[np.triu_indices(len(pres), 1)].mean())
            D, norm = Dg[g]
            s = edge_true[x]
            Xs = [i for i in range(n) if (s >> i) & 1 and (gsets[g] >> i) & 1]
            Ys = [i for i in range(n) if (Bm >> i) & 1 and not (s >> i) & 1 and (gsets[g] >> i) & 1]
            if Xs and Ys:
                vals.append((D[x, Xs].mean() - D[x, Ys].mean()) / norm)
        sc[x] = float(np.median(vals)) if vals else None
    pairs = cherries = 0
    correct = 0.0
    unusable = 0
    for i, x in enumerate(F):
        for z in F[i + 1:]:
            if edge_true[x] != edge_true[z]:
                continue
            s = edge_true[x]
            R = restrict(T, Bm_nr | (1 << x) | (1 << z))
            xn, zn = (s | 1 << x) in R, (s | 1 << z) in R
            if not (xn or zn):
                cherries += 1
                continue
            pairs += 1
            if sc[x] is None or sc[z] is None or sc[x] == sc[z]:
                correct += 0.5
                unusable += sc[x] is None or sc[z] is None
            elif (sc[x] < sc[z]) == xn:
                correct += 1
    row["t0"] = {"pairs": pairs, "correct": correct, "cherries": cherries, "unusable": unusable,
                 "acc": correct / pairs if pairs else None, "frag": len(F)}

    # oracle ceiling
    r = json.load(open(f"{d}/row.json"))
    trees = {"cast": f"{d}/m.{r['cast_pick']}.bestTree.newick", "cast_sp": f"{d}/m.cast_sp.bestTree.newick"}
    Fn = len(F)
    nB = pc(Bm)
    row["oracle"] = {}
    for k, path in list(trees.items()) + [("truth", None)]:
        C = T if path is None else rclades(open(path).read(), idx, r0)
        res = {"nrf": nrf_clades(C, T, n), "bb_nrf": nrf_clades(restrict(C, Bm_nr), restrict(T, Bm_nr), nB)}
        if path is not None:
            res["stored_nrf"] = r["score"][k]["nRF"]
            res["edge_ok"] = float(np.mean([attach_edge(C, x, Bm_nr) == edge_true[x] for x in F]))
        for lab, con in (("A", True), ("B", False)):
            Co, ps = oracle(C, T, F, Bm_nr, con)
            res[f"or{lab}"] = nrf_clades(Co, T, n)
            res[f"or{lab}_passes"] = ps
        row["oracle"][k] = res
    row["secs"] = round(time.time() - t0, 1)
    print(json.dumps({"run": name, "acc": row["t0"]["acc"], "pairs": pairs, "cast": row["oracle"]["cast"]["nrf"],
                      "orA": row["oracle"]["cast"]["orA"], "orB": row["oracle"]["cast"]["orB"],
                      "truthA": row["oracle"]["truth"]["orA"], "secs": row["secs"]}), flush=True)
    return row


def summarize(rows, secs):
    out = []
    p = out.append
    p("screen_FBL: T0 of angle 4 (branch-length side order of co-attached fragmentary taxa) and oracle ceiling")
    p("criteria in the docstring of pilot/screen_FBL.py, fixed before the run\n")
    blocked = [r for r in rows if "blocked" in r]
    if blocked:
        p("BLOCKED: " + "; ".join(f"{r['run']}: {r['blocked']}" for r in blocked[:10]))
        p("\nVERDICT: BLOCKED")
        return "\n".join(out), {"verdict": "BLOCKED"}
    p("gene-tree correspondence: 200/200 lines matched in all %d datasets; fragmentary set = seeded draw in %d/%d" %
      (len(rows), sum(r["frag_check"] for r in rows), len(rows)))
    tr = [r["oracle"]["truth"] for r in rows]
    p("oracle self check on the true tree: max nRF oracle-A %.4f, oracle-B %.4f" % (max(x["orA"] for x in tr), max(x["orB"] for x in tr)))
    dif = max(abs(r["oracle"][k]["nrf"] - r["oracle"][k]["stored_nrf"]) for r in rows for k in ("cast", "cast_sp"))
    p("nRF recomputed vs row.json: max abs difference %.4f\n" % dif)

    def acc(R):
        P = sum(r["t0"]["pairs"] for r in R)
        return sum(r["t0"]["correct"] for r in R) / P if P else float("nan"), P
    p(f"{'T0 side-order accuracy':<26} {'f25':>14} {'f50':>14} {'f75':>14} {'pooled':>14}   cherries unusable")
    S = {}
    for ils in ("10M", "500K"):
        for gt in ("est", "true"):
            R = [r for r in rows if r["ils"] == ils and r["gt"] == gt]
            cells = []
            for fc in ("f25", "f50", "f75"):
                a, P = acc([r for r in R if r["f"] == fc])
                cells.append(f"{a:.3f} ({P:5d})")
                S[f"{ils}|{gt}|{fc}"] = {"acc": a, "pairs": P}
            a, P = acc(R)
            S[f"{ils}|{gt}|pooled"] = {"acc": a, "pairs": P}
            p(f"{ils + ' ' + gt:<26} " + " ".join(f"{c:>14}" for c in cells) + f" {a:.3f} ({P:5d})" +
              f"   {sum(r['t0']['cherries'] for r in R):8d} {sum(r['t0']['unusable'] for r in R):8d}")
    p("  (pairs in brackets; cherries excluded; unusable = pairs with a taxon lacking a usable gene, scored 0.5)\n")
    p(f"{'oracle ceiling (mean nRF)':<22} {'n':>3} {'full':>7} {'backbone':>8} {'edgeOK':>7} {'oracle-A':>8} {'oracle-B':>8} {'gain A':>7} {'gain B':>7}")
    O = {}
    for k in ("cast", "cast_sp"):
        for gt in ("est", "true"):
            for ils in ("10M", "500K", "both"):
                for fc in ("f25", "f50", "f75"):
                    R = [r["oracle"][k] for r in rows if r["gt"] == gt and r["f"] == fc and (ils == "both" or r["ils"] == ils)]
                    m = {q: float(np.mean([x[q] for x in R])) for q in ("nrf", "bb_nrf", "edge_ok", "orA", "orB")}
                    m["gainA"], m["gainB"], m["n"] = m["nrf"] - m["orA"], m["nrf"] - m["orB"], len(R)
                    O[f"{k}|{gt}|{ils}|{fc}"] = m
                    p(f"{k + ' ' + gt + ' ' + ils + ' ' + fc:<22} {len(R):3d} {m['nrf']:7.3f} {m['bb_nrf']:8.3f} {m['edge_ok']:7.2f}"
                      f" {m['orA']:8.3f} {m['orB']:8.3f} {m['gainA']:7.3f} {m['gainB']:7.3f}")
    p("  oracle-A: backbone and each taxon's backbone edge from the method's tree, arrangement along the edge from the truth")
    p("  oracle-B: backbone from the method's tree, fragmentary taxa placed anywhere from the truth; both greedy (lower bounds on the gain)\n")
    g1 = S["10M|est|pooled"]["acc"]; g2 = S["500K|est|pooled"]["acc"]
    c50 = O["cast|est|both|f50"]["gainA"]; c75 = O["cast|est|both|f75"]["gainA"]
    G1, G2, C1 = g1 >= 0.70, g2 >= 0.60, c50 >= 0.03 and c75 >= 0.03
    p("Criteria")
    p(f"  G1 10M est pooled accuracy {g1:.3f} (>= 0.70) -> {'pass' if G1 else 'fail'}")
    p(f"  G2 500K est pooled accuracy {g2:.3f} (>= 0.60) -> {'pass' if G2 else 'fail'}")
    p(f"  C1 CAST est oracle-A gain f50 {c50:.3f}, f75 {c75:.3f} (both >= 0.03) -> {'pass' if C1 else 'fail'}")
    v = "GO" if G1 and G2 else "NO-GO"
    p(f"\nVERDICT: {v}   pursue lever: {'yes' if v == 'GO' and C1 else 'no'}")
    p(f"runtime {secs:.0f} s wall, {sum(r['secs'] for r in rows):.0f} s summed over datasets")
    return "\n".join(out), {"verdict": v, "G1": g1, "G2": g2, "C1": [c50, c75], "t0": S, "oracle": O}


def init():
    os.nice(19)


if __name__ == "__main__":
    W = min(2, int(sys.argv[1]) if len(sys.argv) > 1 else 2)
    os.nice(19)
    os.makedirs(TMP, exist_ok=True)
    dirs = sorted(glob.glob(f"{HERE}/data/full/njm_frag/*"))
    if os.environ.get("FBL_ONLY"):
        dirs = [x for x in dirs if os.path.basename(x) in os.environ["FBL_ONLY"].split(",")]
    t = time.time()
    with Pool(W, initializer=init) as pool:
        rows = pool.map(run_one, dirs, chunksize=1)
    s, summ = summarize(rows, time.time() - t)
    if os.environ.get("FBL_ONLY"):
        json.dump(rows, open(f"{TMP}/smoke.json", "w"))
        print(s)
        sys.exit()
    json.dump({"summary": summ, "rows": rows}, open(f"{HERE}/results/full/screen_FBL.json", "w"))
    open(f"{HERE}/results/full/screen_FBL.txt", "w").write(s + "\n")
    print(s)
