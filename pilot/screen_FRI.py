"""Pre-registered screen FRI (2026-12-11): does re-inserting fragmentary taxa into CAST's tree by gene-tree topology
(screen_FPL's P3 placement plus the screen_FBL order) lower nRF on data that played no part in finding the idea?
Laptop only (os.nice(19), at most 4 worker processes, BLAS threads 1). No search.

Background, and what was fixed with knowledge of which results
  The idea is post hoc. screen_FPL (results/full/screen_FPL.txt, 2026-12-11) reported, as a report-only row, that
  inserting the fragmentary taxa of the 120 local njm_frag datasets at their P3 edges with the screen_FBL order gives
  mean nRF 0.284/0.465/0.715 against 0.291/0.502/0.759 for the CAST tree (est gene trees, f25/f50/f75, both heights),
  and 0.289/0.488/0.739 with CAST's own placement and the same order. Those numbers, the screen_FPL exact-edge table
  and the screen_FBL results were known when this docstring was written. The GO thresholds (-0.02 pooled and beyond
  -delta_1, +0.01 per cell, +0.005 per harm-guard group) and the design of the harm guard come from the task brief of
  2026-12-11, written with knowledge of the same numbers. The identification threshold (5% of the genes) was fixed
  from the designs of the two fragmentary simulators (below) before any presence count of the held-out, harm-guard or
  1000-taxon data was computed. Seen before this docstring was written, without any FRI result: the directory names
  and file lists of the harm-guard designs; the stored pick, Asteroid scores and stored nRF of CAST for two datasets
  (njm_rand 10M_1_est_r4, njm 10M_1_est_c8); that reps 11-20 of 100tax-3000gen exist only in the downloaded archives
  (never extracted locally before, so no local analysis used them); that only reps 1-2 of the 1000-taxon frag sets
  hold trees on ada (reps 3-5 are stubs with "scope cut to reps 1-2", so 12 of the 30 named datasets exist); and that
  the 1000-taxon genes.tre has no branch lengths. The criteria below are not to be changed after the run. A sha256 of
  this docstring and a copy of it are stored in the temporary directory at the freeze and re-checked in the summary.

Identification rule R (data only; the simulator's list is never used by FRI)
  With G = number of lines of genes.tre, taxon x is flagged as fragmentary (x in F^) if it is present in fewer than
  0.05 G lines. Reason: the 101-taxon simulator (njm_fragmentary.py) puts each fragmentary taxon in M = 5 of 200
  genes (2.5%) and every other taxon in each gene with probability 0.9; the 1000-taxon simulator (njm1000_pilot.py)
  uses FRAG_M = 11 of 1000 genes (1.1%) with the same dropout. A cut at 5% lies at twice the 101-taxon fragmentary
  rate and far below the backbone rate. Recall and precision of F^ against the simulator's seeded draw
  (rng.sample of njm_fragmentary.frag_presence / njm1000_pilot.frag_presence, seeds njm-frag-<ils>-<rep>-<gt>-<f>
  and njm-frag-<ils>-<rep>-est-f<F>) are reported per data set; they do not enter the criteria.

Arms (fixed before any result)
  CAST = the official CAST tree of the data set (defined per data set below).
  FRI: B^ = taxa not in F^, r0 = lowest-indexed taxon of B^. Backbone = CAST tree restricted to B^. Each x in F^ is
    placed by P3 exactly as in screen_FPL (pilot/screen_FPL.py, method P3): for each line g of genes.tre containing x,
    K_g = (taxa of g in B^) + {x}; the score of backbone edge e in g is the number of nontrivial splits shared by the
    backbone with x inserted on e, restricted to K_g, and line g restricted to K_g; the P3 score is the sum over the
    lines containing x; the largest sum wins; ties are broken by screen_FPL's pick() with random.Random(
    "fpl-<dataset name>-P3-cast-<taxon index>"). Taxa sharing an edge with split side c are ordered by the screen_FBL
    score s(x) (median over the genes of x of (mean patristic distance to the c-side backbone taxa present in the
    gene minus the mean to the other backbone taxa present) / mean patristic distance over all pairs of the gene),
    ascending, taxa without a usable gene last, ties by label, and inserted as a caterpillar from the c side
    (screen_FPL.build_tree). Source gene trees whose branch lengths are all zero are skipped in s(x), as in
    screen_FPL. If F^ is empty, FRI = CAST.
  CAST+ord (report only): the same construction with each x in F^ kept on the backbone edge it has in the CAST tree
    (screen_FPL "CAST+ins").
  Patristic distances come from the source gene trees with branch lengths. Matching of lines to source trees:
    held-out data, line g = source tree g (checked as in screen_FBL: 200 lines; source g restricted to the taxa of
    line g has the same splits; one failure stops the run with verdict BLOCKED). Harm-guard data, where genes with
    fewer than 4 taxa were dropped: each line is matched to the first later unused source tree whose restriction has
    the same splits; a line without a match gives no branch-length evidence. 1000-taxon data: only m.cast.tre,
    genes.tre and species.tre are copied and genes.tre has no branch lengths, so every taxon lacks a usable gene and
    co-attached taxa are ordered by label (pre-registered restriction of the 1000-taxon arm).
  P3 implementation: the 101-taxon runs compute P3 with screen_FPL's code and also with an equivalent vectorized
    version; any difference in any score vector stops the run with verdict BLOCKED. The 1000-taxon runs use the
    vectorized version only (screen_FPL's code is quadratic in the backbone size per taxon and gene).
  nRF = screen_FBL.nrf_clades against the true species tree (RF over nontrivial splits / 2(n-3)). Delta = nRF(arm) -
    nRF(CAST) per data set.

Data
  H (held-out, primary): NJMerge 100tax-3000gen reps 11-20 of 10M and 500K (10 per tree height; reps 1-10 are the
    njm_frag discovery data; the archives hold 20 reps), extracted from downloads/simdata/njmerge_full/{kstqd,i8fr1}.tgz
    (fasttree-exon.tre, true-genes.tre, true-species.tre) into the temporary directory. Built with njm.load, njm_fragmentary.frag_presence
    (seed "njm-frag-<ils>-<rep>-<gt>-<f>", f in 0.25, 0.5, 0.75) and onekp.write_genes, the same builder and seeding as
    data/full/njm_frag; est and true gene trees; 120 data sets. CAST = pilot/cast.py on genes.tre (m.cast.tre).
    Builder check before any held-out result: rebuilding njm_frag 10M_1_est_f50, 500K_3_true_f25 and 10M_7_est_f75 with
    this script must reproduce their stored genes.tre and species.tre byte for byte; otherwise BLOCKED.
  K (1000-taxon, secondary): data/full/njm1000/<ils>_<rep>_est_f<25|50|75> on ada, the 12 data sets that hold trees
    (reps 1-2), est gene trees, 1000 genes. CAST = the stored m.cast.tre.
  Harm guard: local non-fragmentary designs, 20 data sets each, sampled by random.Random("fri-guard-<group>").sample of
    the sorted eligible names (both heights, both gene-tree kinds): c8 = data/full/njm/*_c8; B = njm_clade *_B1-3;
    O = njm_clade *_O1; OB = njm_clade *_OB1-3; rand = njm_rand (r2, r4, r8). Eligible = genes.tre, species.tre and the
    official CAST tree present. Official CAST: njm_clade, row.json cast_pick -> m.<pick>.bestTree.newick; njm c8 and
    njm_rand, cal1.json pick (the two-start rule of cast.py with one-round ASTRID-Cal) -> cal1.cast_cal.bestTree.newick
    or the stored CAST-SP tree (v2.cast_sp for c8, m.cast_sp for rand). Check: recomputed nRF of the CAST tree equals the
    stored nRF (row.json score or cal1.json score) within 0.001, else BLOCKED.
  Reproduction check (not a result): FRI with rule R on the 120 local njm_frag data sets must give F^ = the seeded draw
    and reproduce screen_FPL.json's per-data-set P3+ins, CAST+ins and CAST-tree nRF within 1e-12, else BLOCKED.

Pre-registered criteria (est gene trees of H decide; true gene trees, CAST+ord and the per-height rows are report only)
  G1  mean Delta(FRI) over the 60 est data sets of H <= -0.02 and <= -delta_1, with delta_1 = 2 sigma / sqrt(60)
      rounded up to a multiple of 0.005 (sigma = sample SD of the 60 per-data-set Deltas).
  G2  no (f, tree height) cell of H est (6 cells of 10) has mean Delta(FRI) > +0.01.
  G3  harm guard: in each of c8, B, O, OB, rand the mean Delta(FRI) over its 20 data sets is <= +0.005.
  G4  1000-taxon no-harm bound: mean Delta(FRI) over the 1000-taxon data sets is <= +0.005.
  VERDICT GO (to a T2/T3 that integrates FRI as a CAST post-step) if G1-G4 all pass, otherwise NO-GO; BLOCKED if a check
  fails. Reported next to the verdict: the share of harm-guard data sets where R flags any taxon, the mean number of
  flagged taxa, recall/precision of R, and the share of F^ taxa that P3 moves off CAST's edge.

Output: results/full/screen_FRI.{json,txt}, one row per data set in results/full/fri/<set>__<name>.json.
Temporary files: $FRI_TMP (default $TMPDIR/cast_fri): src/ (extracted reps), data/ (held-out data sets and CAST runs), njm1000/
(copied files), docstring.sha256 and docstring.frozen.txt.
  python screen_FRI.py [workers<=4]      (stages: checks, held-out build + CAST, FRI on all sets, summary)
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import ast, glob, hashlib, json, math, random, subprocess, sys, time
from multiprocessing import Pool
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from screen_FBL import (dtree, node_masks, splits_restricted, rclades, patristic, nrf_clades, restrict, attach_edge,
                        SRC, FILES, NGENES, pc)
from screen_FPL import Backbone, pick, gene_split_set, build_tree

TMP = os.environ.get("FRI_TMP", os.path.join(os.environ.get("TMPDIR", "/tmp"), "cast_fri"))
ROWS = f"{HERE}/results/full/fri"
THRESH = 0.05
HO_SRC = f"{TMP}/src"
FS = (0.25, 0.5, 0.75)
GUARD = ("c8", "B", "O", "OB", "rand")
_B = None


def builder():
    """njm_fragmentary / njm / onekp, imported with an argv that njm parses at import."""
    global _B
    if _B is None:
        old = sys.argv
        sys.argv = [old[0], HO_SRC, "10", "est,true"]
        try:
            import njm_fragmentary as nf, njm, onekp
        finally:
            sys.argv = old
        _B = (nf, njm, onekp)
    return _B


def build_frag(ils, rep, kind, f, d, src_root):
    nf, njm, onekp = builder()
    njm.SRC = f"{src_root}/gene-trees"
    os.makedirs(d, exist_ok=True)
    st, gts, taxa = njm.load(ils, rep, kind)
    open(f"{d}/species.tre", "w").write(onekp.clean(st) + "\n")
    gene_taxa = [{l.taxon.label for l in t.leaf_node_iter()} for t in gts]
    pres, frag = nf.frag_presence(taxa, gene_taxa, f, random.Random(f"njm-frag-{ils}-{rep}-{kind}-{f}"))
    onekp.write_genes(gts, pres, f"{d}/genes.tre")
    return frag


# ---------- P3 ----------
def p3_slow(bb, x, genes, gsets, gmasks, Bm):
    sc3 = np.zeros(bb.K)
    xb = 1 << x
    for g in genes:
        Kg = (gsets[g] & Bm) | xb
        rg = (Kg & -Kg).bit_length() - 1
        Gs = gene_split_set(gmasks[g], Kg, rg)
        for k, c in enumerate(bb.cl):
            ms = [(a | xb) if (a != c and a & c == c) else a for a in bb.cl] + [c | xb]
            sc3[k] += len(gene_split_set(ms, Kg, rg) & Gs)
    return sc3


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


# ---------- FRI on one data set ----------
def fri_core(name, lines, cast_nw, species_nw, srcT=None, sim_F=None, check_slow=False):
    """lines: gene Newicks; srcT: list (per line) of dendropy source trees with branch lengths or None."""
    st = dtree(species_nw)
    taxa = sorted(l.taxon.label for l in st.leaf_node_iter())
    n, idx = len(taxa), {x: i for i, x in enumerate(taxa)}
    G = len(lines)
    gsets, gmasks = [], []
    for l in lines:
        mg, Lg = node_masks(dtree(l), idx)
        gsets.append(Lg); gmasks.append(mg)
    cnt = np.array([sum((L >> i) & 1 for L in gsets) for i in range(n)])
    F = [i for i in range(n) if cnt[i] < THRESH * G]
    row = {"run": name, "n": n, "G": G, "flagged": len(F)}
    if sim_F is not None:
        S = {idx[t] for t in sim_F if t in idx}
        tp = len(S & set(F))
        row.update(sim=len(S), tp=tp, recall=tp / len(S) if S else None, precision=tp / len(F) if F else None,
                   sim_equal=sorted(S) == F)
    full = (1 << n) - 1
    Fm = sum(1 << x for x in F)
    Bm = full ^ Fm
    r0 = (Bm & -Bm).bit_length() - 1
    Bm_nr = Bm & ~(1 << r0)
    C = rclades(cast_nw, idx, r0)
    T = rclades(species_nw, idx, r0)
    row["nrf_cast"] = nrf_clades(C, T, n)
    if not F:
        row.update(nrf_fri=row["nrf_cast"], nrf_ord=row["nrf_cast"], moved=0, exact_cast=0, exact_fri=0)
        return row
    Bl = [i for i in range(n) if (Bm >> i) & 1]
    bb = Backbone(restrict(C, Bm_nr), n)
    Sub = bb.sub
    Strict = Sub & ~np.eye(bb.K, dtype=bool)
    genes_of = {x: [g for g in range(G) if (gsets[g] >> x) & 1] for x in F}
    place_fri, place_cast = {}, {}
    slow_diff = 0
    for x in F:
        sc = p3_fast(bb, x, genes_of[x], gsets, gmasks, Bm, Sub, Strict)
        if check_slow:
            slow_diff += int(not np.array_equal(sc, p3_slow(bb, x, genes_of[x], gsets, gmasks, Bm)))
        place_fri[x] = bb.cl[pick(sc, random.Random(f"fpl-{name}-P3-cast-{x}"), larger=True)]
        place_cast[x] = attach_edge(C, x, Bm_nr)
    if check_slow:
        row["p3_slow_diff"] = slow_diff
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
    okey = lambda x, c: (sfbl(x, c) is None, sfbl(x, c) or 0.0, taxa[x])
    row["nrf_fri"] = nrf_clades(build_tree(bb, place_fri, okey, F, Bm_nr), T, n)
    row["nrf_ord"] = nrf_clades(build_tree(bb, place_cast, okey, F, Bm_nr), T, n)
    tedge = {x: attach_edge(T, x, Bm_nr) for x in F}
    row["moved"] = sum(place_fri[x] != place_cast[x] for x in F)
    row["exact_cast"] = sum(place_cast[x] == tedge[x] for x in F)
    row["exact_fri"] = sum(place_fri[x] == tedge[x] for x in F)
    row["src_genes_used"] = len(Pg)
    return row


def src_lines(ils, rep, kind, root):
    return [l for l in open(f"{root}/100tax-3000gen-{ils}/{int(rep):02d}/{FILES[kind]}") if l.strip()][:NGENES]


def aligned_sources(lines, src, taxa_idx):
    """Exact correspondence (line g = source g); returns trees or a failure string."""
    if len(lines) != NGENES or len(src) != NGENES:
        return f"line counts {len(lines)} / {len(src)}"
    out, bad = [], []
    for g in range(NGENES):
        mg, Lg = node_masks(dtree(lines[g]), taxa_idx)
        stt = dtree(src[g])
        ms, _ = node_masks(stt, taxa_idx)
        if splits_restricted(ms, Lg) != splits_restricted(mg, Lg):
            bad.append(g)
        out.append(stt)
    return out if not bad else f"{len(bad)} genes do not match the source"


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


def taxa_index(species_nw):
    t = sorted(l.taxon.label for l in dtree(species_nw).leaf_node_iter())
    return {x: i for i, x in enumerate(t)}


def save(setname, row):
    row["set"] = setname
    json.dump(row, open(f"{ROWS}/{setname}__{row['run']}.json", "w"))
    return row


# ---------- jobs ----------
def job_repro(d):
    name = os.path.basename(d)
    ils, rep, gt, fc = name.split("_")
    f = int(fc[1:]) / 100
    lines = [l.strip() for l in open(f"{d}/genes.tre") if l.strip()]
    sp = open(f"{d}/species.tre").read()
    idx = taxa_index(sp)
    srcT = aligned_sources(lines, src_lines(ils, rep, gt, SRC), idx)
    if isinstance(srcT, str):
        return {"run": name, "blocked": srcT}
    taxa = sorted(idx)
    sim = random.Random(f"njm-frag-{ils}-{int(rep)}-{gt}-{f}").sample(taxa, round(f * len(taxa)))
    r = json.load(open(f"{d}/row.json"))
    row = fri_core(name, lines, open(f"{d}/m.{r['cast_pick']}.bestTree.newick").read(), sp, srcT, sim)
    row.update(ils=ils, gt=gt, f=fc)
    return save("repro", row)


def job_ho(args):
    ils, rep, kind, f = args
    t0 = time.time()
    name = f"{ils}_{rep}_{kind}_f{round(100 * f)}"
    out = f"{ROWS}/ho__{name}.json"
    if os.path.exists(out):
        return json.load(open(out))
    d = f"{TMP}/data/{name}"
    frag = build_frag(ils, rep, kind, f, d, HO_SRC)
    tc = time.time()
    if not os.path.exists(f"{d}/m.cast.tre"):
        subprocess.run([sys.executable, f"{HERE}/cast.py", f"{d}/genes.tre", f"{d}/m"], check=True, capture_output=True)
    cast_secs = time.time() - tc
    lines = [l.strip() for l in open(f"{d}/genes.tre") if l.strip()]
    sp = open(f"{d}/species.tre").read()
    idx = taxa_index(sp)
    srcT = aligned_sources(lines, src_lines(ils, rep, kind, f"{HO_SRC}/gene-trees"), idx)
    if isinstance(srcT, str):
        return save("ho", {"run": name, "blocked": srcT})
    row = fri_core(name, lines, open(f"{d}/m.cast.tre").read(), sp, srcT, frag, check_slow=True)
    if row.get("p3_slow_diff"):
        row["blocked"] = f"P3 fast and slow differ for {row['p3_slow_diff']} taxa"
    row.update(ils=ils, rep=rep, gt=kind, f=f"f{round(100 * f)}", cast_secs=round(cast_secs, 1),
               secs=round(time.time() - t0, 1), cast_pick=json.load(open(f"{d}/m.cast.json"))["pick"])
    print(json.dumps({k: row.get(k) for k in ("run", "flagged", "recall", "precision", "nrf_cast", "nrf_fri", "secs")}),
          flush=True)
    return save("ho", row)


def job_k(d):
    t0 = time.time()
    name = os.path.basename(d)
    out = f"{ROWS}/k1000__{name}.json"
    if os.path.exists(out):
        return json.load(open(out))
    ils, rep, gt, fc = name.split("_")
    f = int(fc[1:]) / 100
    lines = [l.strip() for l in open(f"{d}/genes.tre") if l.strip()]
    sp = open(f"{d}/species.tre").read()
    taxa = sorted(taxa_index(sp))
    sim = random.Random(f"njm-frag-{ils}-{int(rep)}-est-{fc}").sample(taxa, round(f * len(taxa)))
    row = fri_core(name, lines, open(f"{d}/m.cast.tre").read(), sp, None, sim)
    row.update(ils=ils, rep=rep, gt=gt, f=fc, secs=round(time.time() - t0, 1))
    print(json.dumps({k: row.get(k) for k in ("run", "flagged", "recall", "nrf_cast", "nrf_fri", "secs")}), flush=True)
    return save("k1000", row)


def guard_cast(d, group):
    """Official CAST tree and its stored nRF."""
    if group in ("c8", "rand"):
        c = json.load(open(f"{d}/cal1.json"))
        px = "v2" if group == "c8" else "m"
        path = f"{d}/cal1.cast_cal.bestTree.newick" if c["pick"] == "cast_cal" else f"{d}/{px}.cast_sp.bestTree.newick"
        return path, c["score"]["cast"]["nRF"] if "cast" in c.get("score", {}) else None
    r = json.load(open(f"{d}/row.json"))
    return f"{d}/m.{r['cast_pick']}.bestTree.newick", r["score"]["cast"]["nRF"]


def guard_dirs():
    pat = {"c8": "njm/*_c8", "B": "njm_clade/*_B[123]", "O": "njm_clade/*_O1", "OB": "njm_clade/*_OB[123]",
           "rand": "njm_rand/*_r[248]"}
    out = []
    for g in GUARD:
        el = []
        for d in sorted(glob.glob(f"{HERE}/data/full/{pat[g]}")):
            try:
                p, _ = guard_cast(d, g)
            except (OSError, KeyError, ValueError):
                continue
            if all(os.path.exists(x) for x in (p, f"{d}/genes.tre", f"{d}/species.tre")):
                el.append(d)
        names = sorted(os.path.basename(x) for x in el)
        pickd = random.Random(f"fri-guard-{g}").sample(names, min(20, len(names)))
        out += [(g, f"{os.path.dirname(el[0])}/{nm}", len(names)) for nm in pickd]
    return out


def job_guard(args):
    group, d, nel = args
    t0 = time.time()
    name = os.path.basename(d)
    out = f"{ROWS}/guard_{group}__{name}.json"
    if os.path.exists(out):
        return json.load(open(out))
    ils, rep, gt = name.split("_")[:3]
    lines = [l.strip() for l in open(f"{d}/genes.tre") if l.strip()]
    sp = open(f"{d}/species.tre").read()
    path, stored = guard_cast(d, group)
    idx = taxa_index(sp)
    G = len(lines)
    gsets = [node_masks(dtree(l), idx)[1] for l in lines]
    anyflag = any(sum((L >> i) & 1 for L in gsets) < THRESH * G for i in range(len(idx)))
    srcT = matched_sources(lines, src_lines(ils, rep, gt, SRC), idx) if anyflag else None
    row = fri_core(name, lines, open(path).read(), sp, srcT)
    row.update(group=group, ils=ils, gt=gt, eligible=nel, stored_nrf=stored, secs=round(time.time() - t0, 1),
               src_matched=None if srcT is None else sum(t is not None for t in srcT))
    if stored is not None and abs(row["nrf_cast"] - stored) > 1e-3:
        row["blocked"] = f"CAST nRF {row['nrf_cast']:.4f} vs stored {stored}"
    return save(f"guard_{group}", row)


# ---------- checks ----------
def builder_check():
    res = []
    for ils, rep, kind, f in (("10M", 1, "est", 0.5), ("500K", 3, "true", 0.25), ("10M", 7, "est", 0.75)):
        name = f"{ils}_{rep}_{kind}_f{round(100 * f)}"
        d = f"{TMP}/check/{name}"
        build_frag(ils, rep, kind, f, d, os.path.dirname(SRC))
        ref = f"{HERE}/data/full/njm_frag/{name}"
        ok = all(open(f"{d}/{x}").read() == open(f"{ref}/{x}").read() for x in ("genes.tre", "species.tre"))
        res.append((name, ok))
    return res


# ---------- summary ----------
def summarize(rows, checks, secs):
    out = []
    p = out.append
    p("screen_FRI: fragmentary re-insertion into CAST's tree by P3 + FBL order, held-out data (pre-registered)")
    doc = ast.get_docstring(ast.parse(open(os.path.abspath(__file__)).read()), clean=False)
    h = hashlib.sha256(doc.encode()).hexdigest()
    try:
        frozen = open(f"{TMP}/docstring.sha256").read().strip()
        same_copy = open(f"{TMP}/docstring.frozen.txt").read() == doc
    except OSError:
        frozen, same_copy = "missing", False
    p(f"docstring sha256 {h[:16]}... frozen {frozen[:16]}... -> {'MATCH' if h == frozen else 'MISMATCH'}; "
      f"frozen copy {'identical' if same_copy else 'DIFFERENT'}\n")
    by = lambda s: [r for r in rows if r["set"] == s]
    blocked = [r for r in rows if "blocked" in r]
    bc = checks["builder"]
    rp = by("repro")
    fpl = {r["run"]: r["bb"]["cast"] for r in json.load(open(f"{HERE}/results/full/screen_FPL.json"))["rows"]}
    rep_bad = [r["run"] for r in rp if not r.get("sim_equal") or
               abs(r["nrf_fri"] - fpl[r["run"]]["P3"]["nrf_ins"]) > 1e-12 or
               abs(r["nrf_ord"] - fpl[r["run"]]["CAST"]["nrf_ins"]) > 1e-12 or
               abs(r["nrf_cast"] - fpl[r["run"]]["cast_tree_nrf"]) > 1e-12]
    p("deviation: the first run crashed in the harm guard because clade-design data sets prune absent taxa and the source"
      " gene trees still hold them; source trees are now pruned to the data set's taxa (branch lengths summed) before"
      " line matching. Code fix only; criteria unchanged; rows computed before the crash were kept")
    p("checks")
    p(f"  builder reproduces stored njm_frag genes.tre/species.tre: {bc}")
    p(f"  reproduction of screen_FPL on 120 njm_frag sets (F^ = seeded draw; P3+ins, CAST+ins, CAST nRF): "
      f"{len(rp) - len(rep_bad)}/{len(rp)} match" + (f"; mismatches {rep_bad[:5]}" if rep_bad else ""))
    ho = by("ho")
    p(f"  held-out: {len(ho)} data sets; source correspondence 200/200 and P3 fast = slow in "
      f"{sum('blocked' not in r for r in ho)}/{len(ho)}")
    gd = [r for r in rows if r["set"].startswith("guard_")]
    p(f"  harm guard: CAST nRF recomputed = stored in {sum('blocked' not in r for r in gd)}/{len(gd)}")
    bad = blocked or not all(ok for _, ok in bc) or rep_bad
    if bad:
        p("BLOCKED: " + "; ".join(f"{r['set']}/{r['run']}: {r['blocked']}" for r in blocked[:10]))
        p("\nVERDICT: BLOCKED")
        return "\n".join(out), {"verdict": "BLOCKED", "sha256": h, "sha_match": h == frozen}

    def ident(R):
        sim = sum(r["sim"] for r in R); tp = sum(r["tp"] for r in R); fl = sum(r["flagged"] for r in R)
        return tp / sim if sim else float("nan"), tp / fl if fl else float("nan")
    p("\nidentification rule R (present in < 5% of the genes) vs the simulator's seeded draw, pooled over taxa")
    for lab, R in (("held-out", ho), ("1000-taxon", by("k1000")), ("njm_frag (repro)", rp)):
        if R:
            rc, pr = ident(R)
            p(f"  {lab:<18} recall {rc:.4f} precision {pr:.4f}  exact set in {sum(r['sim_equal'] for r in R)}/{len(R)}")

    mean = lambda v: float(np.mean(v)) if len(v) else float("nan")
    S = {}
    p(f"\n{'held-out (reps 11-20)':<22} {'n':>3} {'CAST':>7} {'FRI':>7} {'dFRI':>7} {'CAST+ord':>8} {'dOrd':>7}"
      f" {'moved':>6} {'exactC':>6} {'exactF':>6}")
    for gt in ("est", "true"):
        for ils in ("10M", "500K", "both"):
            for fc in ("f25", "f50", "f75", "all"):
                R = [r for r in ho if r["gt"] == gt and (ils == "both" or r["ils"] == ils) and (fc == "all" or r["f"] == fc)]
                fl = sum(r["flagged"] for r in R)
                m = {"n": len(R), "cast": mean([r["nrf_cast"] for r in R]), "fri": mean([r["nrf_fri"] for r in R]),
                     "ord": mean([r["nrf_ord"] for r in R]), "d": mean([r["nrf_fri"] - r["nrf_cast"] for r in R]),
                     "dord": mean([r["nrf_ord"] - r["nrf_cast"] for r in R]),
                     "moved": sum(r["moved"] for r in R) / fl if fl else 0,
                     "exc": sum(r["exact_cast"] for r in R) / fl if fl else 0,
                     "exf": sum(r["exact_fri"] for r in R) / fl if fl else 0}
                S[f"{gt}|{ils}|{fc}"] = m
                p(f"{gt + ' ' + ils + ' ' + fc:<22} {m['n']:3d} {m['cast']:7.3f} {m['fri']:7.3f} {m['d']:+7.3f}"
                  f" {m['ord']:8.3f} {m['dord']:+7.3f} {m['moved']:6.3f} {m['exc']:6.3f} {m['exf']:6.3f}")
    p("  dFRI/dOrd = mean per-data-set nRF change vs CAST; moved = share of flagged taxa P3 puts on another edge than CAST;")
    p("  exactC/exactF = share of flagged taxa on their true backbone edge, CAST / FRI")
    est = [r for r in ho if r["gt"] == "est"]
    dl = np.array([r["nrf_fri"] - r["nrf_cast"] for r in est])
    sig = float(dl.std(ddof=1)) if len(dl) > 1 else float("nan")
    delta1 = math.ceil(round(2 * sig / math.sqrt(len(dl)) / 0.005, 9)) * 0.005
    md = float(dl.mean())
    G1 = md <= -0.02 and md <= -delta1
    cells = {f"{ils} {fc}": S[f"est|{ils}|{fc}"]["d"] for ils in ("10M", "500K") for fc in ("f25", "f50", "f75")}
    G2 = all(v <= 0.01 for v in cells.values())

    p(f"\n{'harm guard':<10} {'n':>3} {'elig':>5} {'flagged sets':>12} {'mean flagged':>12} {'CAST':>7} {'dFRI':>8} {'dOrd':>8}")
    GS = {}
    for g in GUARD:
        R = by(f"guard_{g}")
        m = {"n": len(R), "flag_sets": sum(r["flagged"] > 0 for r in R), "mean_flag": mean([r["flagged"] for r in R]),
             "cast": mean([r["nrf_cast"] for r in R]), "d": mean([r["nrf_fri"] - r["nrf_cast"] for r in R]),
             "dord": mean([r["nrf_ord"] - r["nrf_cast"] for r in R]), "eligible": R[0]["eligible"] if R else 0}
        GS[g] = m
        p(f"{g:<10} {m['n']:3d} {m['eligible']:5d} {m['flag_sets']:12d} {m['mean_flag']:12.2f} {m['cast']:7.3f}"
          f" {m['d']:+8.4f} {m['dord']:+8.4f}")
    G3 = all(GS[g]["n"] > 0 and GS[g]["d"] <= 0.005 for g in GUARD)

    K = by("k1000")
    p(f"\n{'1000-taxon (order by label)':<28} {'n':>3} {'CAST':>7} {'FRI':>7} {'dFRI':>7} {'CAST+ord':>8} {'dOrd':>7} {'moved':>6} {'exactC':>6} {'exactF':>6}")
    KS = {}
    for ils in ("10M", "500K", "both"):
        for fc in ("f25", "f50", "f75", "all"):
            R = [r for r in K if (ils == "both" or r["ils"] == ils) and (fc == "all" or r["f"] == fc)]
            if not R:
                continue
            fl = sum(r["flagged"] for r in R)
            m = {"n": len(R), "cast": mean([r["nrf_cast"] for r in R]), "fri": mean([r["nrf_fri"] for r in R]),
                 "ord": mean([r["nrf_ord"] for r in R]), "d": mean([r["nrf_fri"] - r["nrf_cast"] for r in R]),
                 "dord": mean([r["nrf_ord"] - r["nrf_cast"] for r in R]), "moved": sum(r["moved"] for r in R) / fl,
                 "exc": sum(r["exact_cast"] for r in R) / fl, "exf": sum(r["exact_fri"] for r in R) / fl}
            KS[f"{ils}|{fc}"] = m
            p(f"{ils + ' ' + fc:<28} {m['n']:3d} {m['cast']:7.3f} {m['fri']:7.3f} {m['d']:+7.3f} {m['ord']:8.3f}"
              f" {m['dord']:+7.3f} {m['moved']:6.3f} {m['exc']:6.3f} {m['exf']:6.3f}")
    kd = KS["both|all"]["d"] if K else float("nan")
    G4 = bool(K) and kd <= 0.005

    p("\nCriteria")
    p(f"  G1 held-out est pooled mean dFRI {md:+.4f} (n {len(dl)}, sigma {sig:.4f}, delta_1 {delta1:.3f});"
      f" needs <= -0.02 and <= -{delta1:.3f} -> {'pass' if G1 else 'fail'}")
    p("  G2 per cell mean dFRI <= +0.01: " + "; ".join(f"{k} {v:+.4f}" for k, v in cells.items()) +
      f" -> {'pass' if G2 else 'fail'}")
    p("  G3 harm guard mean dFRI <= +0.005: " + "; ".join(f"{g} {GS[g]['d']:+.4f}" for g in GUARD) +
      f" -> {'pass' if G3 else 'fail'}")
    p(f"  G4 1000-taxon mean dFRI {kd:+.4f} over {len(K)} data sets (<= +0.005) -> {'pass' if G4 else 'fail'}")
    v = "GO" if G1 and G2 and G3 and G4 else "NO-GO"
    p(f"\nVERDICT: {v}")
    cs = [r["cast_secs"] for r in ho]
    p(f"runtime {secs:.0f} s wall; held-out CAST (cast.py) {sum(cs):.0f} s summed, FRI per data set "
      f"{mean([r['secs'] - r['cast_secs'] for r in ho]):.1f} s (101 taxa, with the slow P3 check), "
      f"{mean([r['secs'] for r in K]):.1f} s (1000 taxa)")
    return "\n".join(out), {"verdict": v, "G1": {"mean": md, "sigma": sig, "delta1": delta1, "n": len(dl), "pass": G1},
                            "G2": {"cells": cells, "pass": G2}, "G3": {"groups": GS, "pass": G3},
                            "G4": {"mean": kd, "n": len(K), "pass": G4}, "held_out": S, "k1000": KS,
                            "builder_check": bc, "repro_mismatch": rep_bad, "sha256": h, "sha_match": h == frozen}


def init():
    os.nice(19)


if __name__ == "__main__":
    W = min(4, int(sys.argv[1]) if len(sys.argv) > 1 else 4)
    os.nice(19)
    os.makedirs(ROWS, exist_ok=True)
    t = time.time()
    checks = {"builder": builder_check()}
    print("builder check", checks["builder"], flush=True)
    if not all(ok for _, ok in checks["builder"]):
        sys.exit("BLOCKED: builder check failed")
    with Pool(W, initializer=init) as pool:
        rp = pool.map(job_repro, sorted(glob.glob(f"{HERE}/data/full/njm_frag/*")), chunksize=1)
        print("repro done", time.time() - t, flush=True)
        ho = pool.map(job_ho, [(ils, rep, kind, f) for ils in ("10M", "500K") for rep in range(11, 21)
                               for kind in ("est", "true") for f in FS], chunksize=1)
        print("held-out done", time.time() - t, flush=True)
        gd = pool.map(job_guard, guard_dirs(), chunksize=1)
        print("guard done", time.time() - t, flush=True)
        kk = pool.map(job_k, sorted(glob.glob(f"{TMP}/njm1000/*_est_f*")), chunksize=1)
    s, summ = summarize(rp + ho + gd + kk, checks, time.time() - t)
    json.dump({"summary": summ, "rows": rp + ho + gd + kk}, open(f"{HERE}/results/full/screen_FRI.json", "w"))
    open(f"{HERE}/results/full/screen_FRI.txt", "w").write(s + "\n")
    print(s)
