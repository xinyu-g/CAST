"""T0 screen FPL (2026-12-11): can branch-length or distance evidence place fragmentary taxa on the correct backbone
edge more often than CAST does? No search. Laptop only.

Background, and what was fixed with knowledge of which results
  screen_FBL (results/full/screen_FBL.txt, finished 2026-12-11) found that CAST puts 0.61 of fragmentary taxa on the
  correct backbone edge with est gene trees (0.74 at 10M, 0.47 at 500K; edgeOK column, per-dataset means) and that a
  placement plus arrangement oracle (oracle-B) would lower the mean nRF of CAST at f50 est from 0.502 to 0.070. The
  same screen found that the branch-length side order of co-attached taxa is right for 0.80 (10M est) and 0.72 (500K
  est) of pairs. Those numbers, the CAST nRF values in row.json and the angles report (research/angles_report_2026-12-09.md,
  angle 4) were known when this docstring was written. The GO thresholds (+0.10 pooled, -0.03 per cell) come from the
  task brief of 2026-12-11, written with knowledge of the same screen_FBL numbers. The three methods, their exact rules,
  the primary method, the backbone choice and the metrics were fixed here before any placement result of any method
  was computed. Data checks that do not involve placements (backbone taxa missing from about 30 of 200 genes; each
  fragmentary taxon in exactly 5 genes; ASTRID D has no NA among backbone pairs and a smallest off-diagonal value of 1)
  were seen before this docstring was written. The criteria below are not to be changed after the run. A sha256 of
  this docstring is stored in the temporary directory at the freeze and re-checked in the summary.

Data
  The 120 datasets data/full/njm_frag/<ils>_<rep>_<gt>_f<25|50|75> of screen_FBL (101 taxa, 200 genes; 10M and 500K;
  reps 1-10; est and true gene trees). Branch-length source gene trees: the first 200 trees of
  downloads/simdata/njmerge_full/gene-trees/100tax-3000gen-<ils>/<rep>/{fasttree-exon.tre (est), true-genes.tre (true)}.
  The correspondence check of screen_FBL is repeated per dataset (200 lines; source tree g restricted to the taxa of
  line g of genes.tre has the same splits as line g), as is the check that the fragmentary set F (taxa present in at
  most 5 genes) equals the seeded draw of njm_fragmentary. One failed check stops the run with verdict BLOCKED.
  Patristic distances come from the source trees. ASTRID D is m.D.csv.

Definitions
  B = backbone = taxa not in F. r0 = lowest-indexed taxon of B. Splits of B are written as the side without r0.
  Backbone tree (primary): the official CAST tree (row.json cast_pick, m.<pick>.bestTree.newick) restricted to B.
    Secondary, report only: the CAST-SP tree (m.cast_sp.bestTree.newick) restricted to B, with CAST-SP as the baseline.
  True backbone edge t(x) of x in F: the split of B induced by the edge that x attaches to in the true species tree
    restricted to B + {x}.
  CAST placement of x: the split of B induced by the edge that x attaches to in the CAST tree restricted to B + {x}.
    This edge is an edge of the backbone tree by construction.
  Each method below picks one edge e of the backbone tree for each x, written as its split of B.
  Exact edge: the predicted split equals t(x). A prediction can be exact only when t(x) is a split of the backbone tree;
    the same holds for CAST.
  Edge distance: e* = the backbone edge whose split side c minimizes |c symmetric-difference t(x)| (ties to fewer taxa,
    then lower mask). Distance = number of internal backbone nodes on the path joining the predicted edge and e*
    (0 when equal, 1 when the edges share a node). Reported as a mean over placed taxa.
  A taxon that a method cannot place (no usable gene) counts as not exact and is left out of the edge-distance mean.
  Ties between edges (P1, P2: score within 1e-9 relative of the best; P3: equal count) are broken by a seeded random
    choice (seed from dataset, method, backbone, taxon).

Methods (data only; the true tree is never used). P1 is primary; P2 and P3 are report only.
  Common placement rule ("FM placement"): given a backbone tree with branch lengths and query distances delta_i from x
    to backbone leaves i, every edge (u lower, v upper, length L) is scored by the weighted least-squares fit of
    delta_i = p + d(attachment point, i) over pendant length p >= 0 and attachment offset 0 <= a <= L, with Fitch-
    Margoliash weights w_i = 1 / max(delta_i, 0.05 m)^2 (m = the mean off-diagonal distance of the input). The score of
    an edge is the minimized weighted sum of squared residuals divided by the number of leaves used. This is the
    APPLES least-squares placement with FM weighting, solved exactly per edge.
  Backbone branch lengths: ordinary least squares fit of the backbone topology to the input distances among the
    backbone leaves used, negative lengths set to 0.
  P1 (primary; per-gene patristic FM placement, summed). For each gene g that contains x, with B_g = backbone taxa
    present in g (other fragmentary taxa are ignored) and |B_g| >= 4: fit backbone branch lengths to the patristic
    distances of source tree g among B_g, place x by the FM placement rule with delta = patristic distances from x to
    B_g, m = mean patristic distance over all pairs of taxa present in g. Edges of the backbone tree are scored as
    they are; edges whose length is not identified by B_g take the least-squares minimum-norm length. The P1 score of
    an edge is the sum of its per-gene scores over the genes of x; the edge with the smallest sum is chosen.
  P2 (ASTRID D, FM placement). Backbone branch lengths fitted by OLS to D among B; x placed by the FM placement rule
    with delta = D[x, i] over backbone taxa i with a defined entry, m = mean of D over backbone pairs.
  P3 (topology-only control; gene-tree bipartition agreement). For each gene g that contains x, K_g = B_g + {x}. The
    score of edge e in gene g is the number of nontrivial splits shared by the backbone tree with x inserted on e,
    restricted to K_g, and line g of genes.tre restricted to K_g. The P3 score is the sum over the genes of x; the edge
    with the largest sum is chosen.

Metrics
  Exact-edge rate = share of fragmentary taxa with an exact prediction, pooled over taxa. Reported for CAST, P1, P2, P3
  by (gene-tree kind, tree height, f), pooled over f, and pooled over both heights, for both backbones.
  Mean edge distance, same breakdown.

Pre-registered criteria (primary backbone; P1 vs CAST; est gene trees decide; true gene trees are report only)
  G1  P1 exact-edge rate pooled over all 60 est datasets (taxon-weighted) >= CAST's pooled rate + 0.10.
  G2  in each of the 6 est cells (10M, 500K) x (f25, f50, f75), P1's exact-edge rate >= CAST's rate - 0.03.
  VERDICT GO (to a T1 that builds a full tree from the backbone plus placements and measures nRF) if G1 and G2 pass,
  otherwise NO-GO. P2 and P3 cannot produce GO; they are reported to show whether distance or topology evidence alone
  carries the signal. Multiplicity: three methods, one primary.

Report only: nRF of a full tree built by insertion
  For each method, every x is put on its predicted backbone edge. Taxa sharing an edge with split side c are ordered by
  the screen_FBL score s(x) (median over the genes of x of (mean patristic distance to the c-side backbone taxa present
  in the gene minus mean to the other backbone taxa present) / mean patristic distance of the gene), ascending, with
  taxa lacking a usable gene last and ties by label, and are inserted as a caterpillar from the c side: the clades
  c + {x1}, c + {x1, x2}, ... are added and every backbone clade strictly containing c gains all of them. Reported for
  CAST placements (same insertion rule), P1, P2, P3, next to the nRF of the CAST tree itself. Mean nRF by cell.

Checks
  Placement self check per dataset: branch lengths drawn from Exp(1) on the true species tree (seeded); exact
  patristic distances; backbone = true tree restricted to B with OLS-fitted lengths; every x in F must be placed by the
  FM placement rule on t(x). Any miss stops the run with verdict BLOCKED.
  CAST exact-edge rate per dataset must equal the screen_FBL edgeOK value (results/full/screen_FBL.json).

Output: results/full/screen_FPL.{json,txt}. Temporary files: $FPL_TMP (default $TMPDIR/cast_fpl).
  python screen_FPL.py [workers<=2]      (os.nice(19); BLAS threads 1; laptop only)
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import ast, glob, hashlib, json, random, sys, time
from multiprocessing import Pool
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from screen_FBL import (dtree, node_masks, splits_restricted, rclades, patristic, nrf_clades, restrict, attach_edge,
                        SRC, FILES, NGENES, M, pc)

TMP = os.environ.get("FPL_TMP", os.path.join(os.environ.get("TMPDIR", "/tmp"), "cast_fpl"))
METHODS = ("P1", "P2", "P3")


# ---------- backbone structure ----------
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
    k = pc(K)
    for mm in masks:
        mm &= K
        if (mm >> rg) & 1:
            mm = K ^ mm
        if 2 <= pc(mm) <= k - 2:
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
    if len(lines) != NGENES or len(src) != NGENES:
        row["blocked"] = f"line counts genes.tre {len(lines)} source {len(src)}"
        return row
    gsets, srcT, gmasks, bad = [], [], [], []
    for g in range(NGENES):
        mg, Lg = node_masks(dtree(lines[g]), idx)
        st = dtree(src[g])
        ms, _ = node_masks(st, idx)
        if splits_restricted(ms, Lg) != splits_restricted(mg, Lg):
            bad.append(g)
        gsets.append(Lg); srcT.append(st); gmasks.append(mg)
    if bad:
        row["blocked"] = f"genes whose topology does not match the source: {bad[:10]} ({len(bad)})"
        return row
    cnt = np.array([sum((L >> i) & 1 for L in gsets) for i in range(n)])
    F = [i for i in range(n) if cnt[i] <= M]
    frng = random.Random(f"njm-frag-{ils}-{int(rep)}-{gt}-{f}")
    drawn = sorted(idx[t] for t in frng.sample(sorted(taxa), round(f * n)))
    if drawn != F:
        row["blocked"] = f"fragmentary set differs from the seeded draw ({len(F)} vs {len(drawn)})"
        return row
    Fm = sum(1 << x for x in F)
    full = (1 << n) - 1
    Bm = full ^ Fm
    r0 = (Bm & -Bm).bit_length() - 1
    Bm_nr = Bm & ~(1 << r0)
    Bl = [i for i in range(n) if (Bm >> i) & 1]
    T = rclades(open(f"{d}/species.tre").read(), idx, r0)
    tedge = {x: attach_edge(T, x, Bm_nr) for x in F}

    # patristic per gene (genes containing any fragmentary taxon)
    genes_of = {x: [g for g in range(NGENES) if (gsets[g] >> x) & 1] for x in F}
    Pg = {}
    for x in F:
        for g in genes_of[x]:
            if g not in Pg:
                D = patristic(srcT[g], idx, n)
                pres = [i for i in range(n) if (gsets[g] >> i) & 1]
                sub = D[np.ix_(pres, pres)]
                Pg[g] = (D, sub[np.triu_indices(len(pres), 1)].mean())
    row["zero_genes"] = sum(1 for g in Pg if not Pg[g][1] > 0)
    # FBL order score relative to an edge side c
    def sfbl(x, c):
        vals = []
        for g in genes_of[x]:
            D, norm = Pg[g]
            if not norm > 0:  # all-zero branch lengths (deviation, see summary)
                continue
            Xs = [i for i in Bl if (c >> i) & 1 and (gsets[g] >> i) & 1]
            Ys = [i for i in Bl if not (c >> i) & 1 and (gsets[g] >> i) & 1]
            if Xs and Ys:
                vals.append((D[x, Xs].mean() - D[x, Ys].mean()) / norm)
        return float(np.median(vals)) if vals else None
    okey = lambda x, c: (sfbl(x, c) is None, sfbl(x, c) or 0.0, taxa[x])

    # ASTRID D
    Dast = np.genfromtxt(f"{d}/m.D.csv", delimiter=",", skip_header=1, missing_values="NA", filling_values=np.nan)[:, 1:]

    # placement self check on the true tree with random lengths
    srng = np.random.default_rng(int(hashlib.sha256(f"fpl-self-{name}".encode()).hexdigest()[:8], 16))
    Tl = sorted(T, key=lambda c: (pc(c), c))
    Ln = srng.exponential(1.0, len(Tl))
    memT = np.array([[(c >> i) & 1 for c in Tl] for i in range(n)], dtype=bool)
    Dself = (memT[:, None, :] ^ memT[None, :, :]).astype(float) @ Ln
    bbT = Backbone(restrict(T, Bm_nr), n)
    Lself = bbT.fit(Bl, Dself)
    ndself = bbT.nodedist(Lself, Bl)
    mself = Dself[np.ix_(Bl, Bl)][np.triu_indices(len(Bl), 1)].mean()
    miss = 0
    for x in F:
        sc = bbT.fm_scores(Lself, Bl, ndself, Dself[x, Bl], mself)
        if bbT.cl[int(np.argmin(sc))] != tedge[x]:
            miss += 1
    row["self_miss"] = miss
    if miss:
        row["blocked"] = f"placement self check missed {miss}/{len(F)}"
        return row

    r = json.load(open(f"{d}/row.json"))
    trees = {"cast": f"{d}/m.{r['cast_pick']}.bestTree.newick", "cast_sp": f"{d}/m.cast_sp.bestTree.newick"}
    row["bb"] = {}
    for bk, path in trees.items():
        C = rclades(open(path).read(), idx, r0)
        bb = Backbone(restrict(C, Bm_nr), n)
        place = {"CAST": {x: attach_edge(C, x, Bm_nr) for x in F}}
        # P2 backbone fit once
        L2 = bb.fit(Bl, Dast)
        m2 = Dast[np.ix_(Bl, Bl)][np.triu_indices(len(Bl), 1)].mean()
        # P1 per-gene fits (cached per gene)
        fits = {}
        for meth in METHODS:
            place[meth] = {}
        for x in F:
            rng = {mm: random.Random(f"fpl-{name}-{mm}-{bk}-{x}") for mm in METHODS}
            # P1
            tot, used = np.zeros(bb.K), 0
            for g in genes_of[x]:
                Bg = [i for i in Bl if (gsets[g] >> i) & 1]
                if len(Bg) < 4 or not Pg[g][1] > 0:  # skip genes with all-zero branch lengths (deviation)
                    continue
                if g not in fits:
                    Lg = bb.fit(Bg, Pg[g][0])
                    fits[g] = (Bg, Lg, bb.nodedist(Lg, Bg))
                Bg, Lg, nd = fits[g]
                tot += bb.fm_scores(Lg, Bg, nd, Pg[g][0][x, Bg], Pg[g][1])
                used += 1
            place["P1"][x] = bb.cl[pick(tot, rng["P1"])] if used else None
            # P2
            lv = [i for i in Bl if not np.isnan(Dast[x, i])]
            if len(lv) >= 3:
                nd2 = bb.nodedist(L2, lv)
                place["P2"][x] = bb.cl[pick(bb.fm_scores(L2, lv, nd2, Dast[x, lv], m2), rng["P2"])]
            else:
                place["P2"][x] = None
            # P3
            sc3 = np.zeros(bb.K)
            xb = 1 << x
            for g in genes_of[x]:
                Kg = (gsets[g] & Bm) | xb
                rg = (Kg & -Kg).bit_length() - 1
                Gs = gene_split_set(gmasks[g], Kg, rg)
                for k, c in enumerate(bb.cl):
                    ms = [(a | xb) if (a != c and a & c == c) else a for a in bb.cl] + [c | xb]
                    sc3[k] += len(gene_split_set(ms, Kg, rg) & Gs)
            place["P3"][x] = bb.cl[pick(sc3, rng["P3"], larger=True)]
        res = {}
        for meth, pl in place.items():
            ex = [pl[x] is not None and pl[x] == tedge[x] for x in F]
            dist = [bb.edge_dist(pl[x], bb.nearest(tedge[x])) for x in F if pl[x] is not None]
            Ct = build_tree(bb, pl, okey, F, Bm_nr)
            res[meth] = {"exact": int(sum(ex)), "n": len(F), "unplaced": sum(pl[x] is None for x in F),
                         "dist_sum": int(sum(dist)), "dist_n": len(dist), "nrf_ins": nrf_clades(Ct, T, n)}
        res["cast_tree_nrf"] = nrf_clades(C, T, n)
        res["true_edge_in_bb"] = sum(tedge[x] in bb.pos for x in F)
        row["bb"][bk] = res
    row["secs"] = round(time.time() - t0, 1)
    p = row["bb"]["cast"]
    print(json.dumps({"run": name, **{k: round(p[k]["exact"] / p[k]["n"], 3) for k in ("CAST",) + METHODS},
                      "secs": row["secs"]}), flush=True)
    return row


def summarize(rows, secs):
    out = []
    p = out.append
    p("screen_FPL: T0 placement of fragmentary taxa on backbone edges (P1 per-gene patristic FM, P2 ASTRID-D FM, P3 gene-tree splits) vs CAST")
    doc = ast.get_docstring(ast.parse(open(os.path.abspath(__file__)).read()), clean=False)
    h = hashlib.sha256(doc.encode()).hexdigest()
    try:
        frozen = open(f"{TMP}/docstring.sha256").read().strip()
    except OSError:
        frozen = "missing"
    p(f"docstring sha256 {h[:16]}... frozen {frozen[:16]}... -> {'MATCH' if h == frozen else 'MISMATCH'}\n")
    blocked = [r for r in rows if "blocked" in r]
    if blocked:
        p("BLOCKED: " + "; ".join(f"{r['run']}: {r['blocked']}" for r in blocked[:10]))
        p("\nVERDICT: BLOCKED")
        return "\n".join(out), {"verdict": "BLOCKED", "sha_match": h == frozen}
    p("deviation: P1 and the FBL order score skip source gene trees whose branch lengths are all zero (mean patristic 0;"
      f" {sum(r.get('zero_genes', 0) for r in rows)} gene/dataset pairs touching a fragmentary taxon); not covered by the docstring")
    p(f"checks: gene-tree correspondence 200/200 and fragmentary set = seeded draw in {len(rows)}/{len(rows)} datasets;"
      f" placement self check misses {sum(r['self_miss'] for r in rows)}")
    try:
        fbl = {r["run"]: r["oracle"]["cast"]["edge_ok"] for r in json.load(open(f"{HERE}/results/full/screen_FBL.json"))["rows"]}
        dif = max(abs(r["bb"]["cast"]["CAST"]["exact"] / r["bb"]["cast"]["CAST"]["n"] - fbl[r["run"]]) for r in rows)
        p(f"CAST exact-edge rate vs screen_FBL edgeOK: max abs difference {dif:.4f}\n")
    except Exception as e:
        dif = None
        p(f"CAST vs screen_FBL check failed: {e}\n")

    def agg(R, bk, meth):
        ex = sum(r["bb"][bk][meth]["exact"] for r in R); nn = sum(r["bb"][bk][meth]["n"] for r in R)
        ds = sum(r["bb"][bk][meth]["dist_sum"] for r in R); dn = sum(r["bb"][bk][meth]["dist_n"] for r in R)
        return {"rate": ex / nn, "n": nn, "dist": ds / dn if dn else float("nan"),
                "nrf": float(np.mean([r["bb"][bk][meth]["nrf_ins"] for r in R])),
                "unplaced": sum(r["bb"][bk][meth]["unplaced"] for r in R)}
    S = {}
    for bk in ("cast", "cast_sp"):
        lab = "CAST" if bk == "cast" else "CAST-SP"
        p(f"=== backbone: {lab} tree restricted to B{' (primary)' if bk == 'cast' else ' (report only)'}; baseline {lab} placement")
        p(f"{'exact-edge rate / mean edge dist':<26} {'n':>5}  " + "  ".join(f"{m:>12}" for m in ("CAST",) + METHODS) + "   trueEdgeInBB")
        for gt in ("est", "true"):
            for ils in ("10M", "500K", "both"):
                for fc in ("f25", "f50", "f75", "all"):
                    R = [r for r in rows if r["gt"] == gt and (ils == "both" or r["ils"] == ils) and (fc == "all" or r["f"] == fc)]
                    a = {m: agg(R, bk, m) for m in ("CAST",) + METHODS}
                    S[f"{bk}|{gt}|{ils}|{fc}"] = a
                    tib = sum(r["bb"][bk]["true_edge_in_bb"] for r in R) / a["CAST"]["n"]
                    p(f"{gt + ' ' + ils + ' ' + fc:<26} {a['CAST']['n']:5d}  " +
                      "  ".join(f"{a[m]['rate']:.3f}/{a[m]['dist']:5.2f}" for m in ("CAST",) + METHODS) + f"   {tib:.3f}")
        p(f"\n{'report-only nRF (mean)':<26} {'n':>5}  {'CAST tree':>9}  " + "  ".join(f"{m + '+ins':>8}" for m in ("CAST",) + METHODS))
        for gt in ("est", "true"):
            for ils in ("10M", "500K", "both"):
                for fc in ("f25", "f50", "f75"):
                    R = [r for r in rows if r["gt"] == gt and (ils == "both" or r["ils"] == ils) and r["f"] == fc]
                    a = S[f"{bk}|{gt}|{ils}|{fc}"]
                    ct = float(np.mean([r["bb"][bk]["cast_tree_nrf"] for r in R]))
                    p(f"{gt + ' ' + ils + ' ' + fc:<26} {len(R):5d}  {ct:9.3f}  " + "  ".join(f"{a[m]['nrf']:8.3f}" for m in ("CAST",) + METHODS))
        p("")
    p("  rate/dist = exact-edge rate pooled over taxa / mean edge distance to the true edge; trueEdgeInBB = share of taxa whose")
    p("  true edge is a split of the backbone tree (ceiling of the exact rate); +ins = predicted edges + FBL caterpillar insertion")
    unp = {m: S["cast|est|both|all"][m]["unplaced"] + S["cast|true|both|all"][m]["unplaced"] for m in METHODS}
    p(f"  unplaced taxa (primary backbone): {unp}\n")
    cP, c0 = S["cast|est|both|all"]["P1"]["rate"], S["cast|est|both|all"]["CAST"]["rate"]
    G1 = cP >= c0 + 0.10
    cells = {f"{ils} {fc}": (S[f"cast|est|{ils}|{fc}"]["P1"]["rate"], S[f"cast|est|{ils}|{fc}"]["CAST"]["rate"])
             for ils in ("10M", "500K") for fc in ("f25", "f50", "f75")}
    G2 = all(a >= b - 0.03 for a, b in cells.values())
    p("Criteria (primary backbone, est)")
    p(f"  G1 P1 pooled exact-edge rate {cP:.3f} vs CAST {c0:.3f} + 0.10 = {c0 + 0.10:.3f} -> {'pass' if G1 else 'fail'}")
    p("  G2 per cell P1 >= CAST - 0.03: " + "; ".join(f"{k} {a:.3f} vs {b:.3f}" for k, (a, b) in cells.items()) +
      f" -> {'pass' if G2 else 'fail'}")
    v = "GO" if G1 and G2 else "NO-GO"
    p(f"\nVERDICT: {v}")
    p(f"runtime {secs:.0f} s wall, {sum(r['secs'] for r in rows):.0f} s summed over datasets")
    return "\n".join(out), {"verdict": v, "G1": [cP, c0], "G2": cells, "sha256": h, "sha_match": h == frozen,
                            "cast_vs_fbl_maxdiff": dif, "cells": S}


def init():
    os.nice(19)


if __name__ == "__main__":
    W = min(2, int(sys.argv[1]) if len(sys.argv) > 1 else 2)
    os.nice(19)
    os.makedirs(TMP, exist_ok=True)
    dirs = sorted(glob.glob(f"{HERE}/data/full/njm_frag/*"))
    only = os.environ.get("FPL_ONLY")
    if only:
        dirs = [x for x in dirs if os.path.basename(x) in only.split(",")]
    t = time.time()
    with Pool(W, initializer=init) as pool:
        rows = pool.map(run_one, dirs, chunksize=1)
    if only:
        json.dump(rows, open(f"{TMP}/smoke.json", "w"))
        print("smoke done", time.time() - t)
        sys.exit()
    s, summ = summarize(rows, time.time() - t)
    json.dump({"summary": summ, "rows": rows}, open(f"{HERE}/results/full/screen_FPL.json", "w"))
    open(f"{HERE}/results/full/screen_FPL.txt", "w").write(s + "\n")
    print(s)
