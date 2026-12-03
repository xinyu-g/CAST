"""Pilot of the proposal pipeline: one ILS level, 2 replicates, 3 missingness conditions.

Stages per replicate: Seq-Gen alignments -> missingness -> true/estimated gene trees
-> ASTRID internode matrix -> NJ*/BioNJ*/MVR*/FastME (R ape), quartet method + wQFM,
ASTRAL -> normalized RF to the true species tree. Times every stage.
"""
import itertools, json, os, random, re, subprocess, sys, time
from multiprocessing import Pool
import numpy as np
import dendropy
from dendropy.calculate import treecompare

P = os.path.dirname(os.path.abspath(__file__))
WQFM = f"{P}/dl/wqfm/wQFM-v1.4/wQFM-v1.4.jar"
# ASTRAL-III by its jar: installing ASTER put its own `astral` binary first on the path
ASTRAL3 = f"java -Xmx8g -jar {sys.prefix}/share/astral-tree-5.7.8-1/astral.5.7.8.jar"
NGENES, NSITES, BACKBONE_GENES, DROPOUT, MIN_CLADE = 200, 500, 40, 0.1, 5
TOL = 1.0  # four-point tie tolerance in internode units
TIMES = {}

def timed(key):
    def deco(f):
        def g(*a, **k):
            t = time.time(); r = f(*a, **k)
            TIMES.setdefault(key, []).append(time.time() - t); return r
        return g
    return deco

def sh(cmd, **kw):
    return subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True, **kw)

def strip(txt):
    return re.sub(r"(\d+)_0_0", r"t\1", txt)

# ---------- simulation ----------
@timed("seqgen")
def simulate_alignments(rep):
    out = f"{P}/data/{rep}/aln"; os.makedirs(out, exist_ok=True)
    for g in range(1, NGENES + 1):
        tre = strip(open(f"{P}/sp/{rep}/g_trees{g:03d}.trees").read())
        open(f"{out}/g{g}.tre", "w").write(tre)
        r = sh(f"seq-gen -mGTR -r 1.0 2.0 1.0 1.0 2.0 1.0 -f 0.3 0.2 0.2 0.3 -a 1.0 -g 4 "
               f"-l {NSITES} -or -q -z {rep*1000+g} < {out}/g{g}.tre")
        seqs = {}
        for line in r.stdout.strip().split("\n")[1:]:
            name, s = line.split()
            seqs[name] = s
        json.dump(seqs, open(f"{out}/g{g}.json", "w"))

# ---------- missingness ----------
def cut_clades(stree, c):
    clades = [stree.seed_node]
    while len(clades) < c:
        ok = [x for x in clades if not x.is_leaf()
              and all(len(ch.leaf_nodes()) >= MIN_CLADE for ch in x.child_nodes())]
        if not ok: break
        big = max(ok, key=lambda x: len(x.leaf_nodes()))
        clades.remove(big); clades.extend(big.child_nodes())
    return [[l.taxon.label for l in x.leaf_nodes()] for x in clades]

def presence(stree, taxa, cond, rng):
    """Return {gene index: set of taxa} for one condition."""
    if cond == "uniform40":
        return {g: {t for t in taxa if rng.random() >= 0.4} for g in range(NGENES)}
    c, b = cond
    sets = cut_clades(stree, c)
    pdm = stree.phylogenetic_distance_matrix()
    lab = {t.label: t for t in stree.taxon_namespace}
    studies = []
    for i, S in enumerate(sets):  # clade study + 2 outgroups from the closest other clade
        j = min((pdm(lab[S[0]], lab[O[0]]), j) for j, O in enumerate(sets) if j != i)[1]
        studies.append(set(S) | set(rng.sample(sets[j], min(2, len(sets[j])))))
    backbone = set()
    for S in sets:
        k = 2 if b == 0 else max(2, round(b * len(S)))
        backbone |= set(rng.sample(S, min(k, len(S))))
    pres = {}
    for g in range(NGENES):
        study = backbone if g < BACKBONE_GENES else studies[(g - BACKBONE_GENES) % len(studies)]
        # sorted so the draws do not depend on set iteration order, which varies across runs
        pres[g] = {t for t in sorted(study) if rng.random() >= DROPOUT}
    return pres, [len(S) for S in sets]

# ---------- gene trees ----------
def fasttree_one(args):
    fa, out = args
    t = time.time()
    sh(f"FastTree -nt -gtr -gamma -quiet {fa} > {out}")
    return time.time() - t

@timed("fasttree_total")
def gene_trees(rep, cname, pres):
    d = f"{P}/data/{rep}/{cname}"; os.makedirs(d, exist_ok=True)
    true_out, jobs = [], []
    for g, keep in pres.items():
        if len(keep) < 4: continue
        t = dendropy.Tree.get(path=f"{P}/data/{rep}/aln/g{g+1}.tre", schema="newick")
        t.retain_taxa_with_labels(keep)
        true_out.append(t.as_string(schema="newick", suppress_rooting=True).strip())
        seqs = json.load(open(f"{P}/data/{rep}/aln/g{g+1}.json"))
        fa = f"{d}/g{g}.fa"
        open(fa, "w").write("".join(f">{k}\n{seqs[k]}\n" for k in sorted(keep)))
        jobs.append((fa, f"{d}/g{g}.ft.tre"))
    with Pool(8) as pool:
        per = pool.map(fasttree_one, jobs)
    TIMES.setdefault("fasttree_each", []).extend(per)
    open(f"{d}/true.tre", "w").write("\n".join(true_out) + "\n")
    est = [open(o).read().strip() for _, o in jobs]
    open(f"{d}/est.tre", "w").write("\n".join(est) + "\n")
    return {"true": f"{d}/true.tre", "est": f"{d}/est.tre"}

# ---------- ASTRID matrix ----------
@timed("astrid_matrix")
def internode_matrix(gt_file, taxa):
    idx = {t: i for i, t in enumerate(taxa)}
    n = len(taxa); S = np.zeros((n, n)); N = np.zeros((n, n))
    for line in open(gt_file):
        t = dendropy.Tree.get(data=line, schema="newick", rooting="force-unrooted")
        t.collapse_basal_bifurcation()
        for e in t.postorder_edge_iter(): e.length = 1.0
        pdm = t.phylogenetic_distance_matrix()
        leaves = [x.taxon for x in t.leaf_node_iter()]
        for a, b in itertools.combinations(leaves, 2):
            i, j = idx[a.label], idx[b.label]
            dist = pdm.distance(a, b) - 1  # internal nodes on the path
            S[i, j] += dist; S[j, i] += dist; N[i, j] += 1; N[j, i] += 1
    D = np.where(N > 0, S / np.maximum(N, 1), np.nan)
    np.fill_diagonal(D, 0.0)
    return D, N

# ---------- distance methods in R ----------
R_SCRIPT = r"""
suppressMessages(library(ape))
a <- commandArgs(TRUE); D <- as.matrix(read.csv(a[1], row.names=1, check.names=FALSE))
N <- as.matrix(read.csv(a[2], row.names=1, check.names=FALSE)); out <- a[3]
V <- ifelse(N > 0, 1 / N, NA); diag(V) <- 0
fits <- list(njs = function() njs(D), bionjs = function() bionjs(D), mvrs = function() mvrs(D, V))
if (!anyNA(D)) fits$fastme <- function() fastme.bal(D, nni=TRUE, spr=TRUE)
for (m in names(fits)) {
  t0 <- proc.time()[3]
  tr <- tryCatch(fits[[m]](), error = function(e) NULL)
  if (is.null(tr)) { cat(m, "FAIL\n"); next }
  cat(m, proc.time()[3] - t0, "\n"); write.tree(tr, paste0(out, ".", m, ".tre"))
}
"""

@timed("ape_methods")
def distance_methods(D, N, taxa, prefix):
    import csv
    for name, M in (("D", D), ("N", N)):
        with open(f"{prefix}.{name}.csv", "w", newline="") as f:
            w = csv.writer(f); w.writerow([""] + taxa)
            for t, row in zip(taxa, M):
                w.writerow([t] + ["NA" if np.isnan(x) else f"{x:.6g}" for x in row])
    rs = f"{P}/ape_methods.R"
    if not os.path.exists(rs) or open(rs).read() != R_SCRIPT:  # parallel workers must never read a half-written script
        tmp = f"{rs}.{os.getpid()}"
        open(tmp, "w").write(R_SCRIPT)
        os.replace(tmp, rs)
    r = sh(f"Rscript {P}/ape_methods.R {prefix}.D.csv {prefix}.N.csv {prefix}")
    trees = {}
    for line in r.stdout.strip().split("\n"):
        m, t = line.split()
        if t == "FAIL":
            trees[m] = None; continue
        TIMES.setdefault("ape_" + m, []).append(float(t))
        trees[m] = f"{prefix}.{m}.tre"
    return trees

# ---------- quartet method ----------
@timed("quartets_compute")
def quartets(D, N, taxa, partial):
    n = len(taxa)
    Q = np.fromiter(itertools.chain.from_iterable(itertools.combinations(range(n), 4)),
                    dtype=np.int16).reshape(-1, 4)
    a, b, c, d = Q.T
    S = np.stack([D[a, b] + D[c, d], D[a, c] + D[b, d], D[a, d] + D[b, c]], axis=1)
    Nm = np.stack([N[a, b], N[c, d], N[a, c], N[b, d], N[a, d], N[b, c]], axis=1)
    Nm = np.where(Nm > 0, Nm, np.inf).min(axis=1)
    nan = np.isnan(S); nmiss = nan.sum(axis=1)
    topo = np.full(len(Q), -1); w = np.zeros(len(Q))
    full = nmiss == 0
    Sf = np.sort(S[full], axis=1)
    topo[full] = np.argmin(S[full], axis=1); w[full] = (Sf[:, 1] - Sf[:, 0]) * Nm[full]
    stats = {"quartets": int(len(Q)), "full": int(full.sum()), "one_sum_missing": int((nmiss == 1).sum())}
    if partial:
        one = nmiss == 1
        Sp = S[one]; miss = np.argmax(np.isnan(Sp), axis=1)
        known = np.sort(np.where(np.isnan(Sp), np.inf, Sp), axis=1)[:, :2]
        gap = known[:, 1] - known[:, 0]
        known_arg = np.argmin(np.where(np.isnan(Sp), np.inf, Sp), axis=1)
        tie = gap < TOL
        topo[one] = np.where(tie, miss, known_arg)
        w[one] = 0.5 * np.abs(gap - TOL) * Nm[one]
    keep = (topo >= 0) & (w > 0)
    stats["written"] = int(keep.sum())
    pairs = np.array([[0, 1, 2, 3], [0, 2, 1, 3], [0, 3, 1, 2]])
    return np.take_along_axis(Q[keep], pairs[topo[keep]], axis=1), w[keep], stats

@timed("wqfm")
def run_wqfm(Qk, wk, taxa, prefix):
    T = np.array(taxa)
    with open(f"{prefix}.wqrts", "w") as f:
        for (i, j, k, l), x in zip(Qk, wk):
            f.write(f"(({T[i]},{T[j]}),({T[k]},{T[l]})); {x:.6g}\n")
    sh(f"java -Xmx16g -jar {WQFM} -i {prefix}.wqrts -o {prefix}.tre")
    size = os.path.getsize(f"{prefix}.wqrts"); os.remove(f"{prefix}.wqrts")
    return f"{prefix}.tre", size

@timed("astral")
def run_astral(gt_file, prefix):
    sh(f"{ASTRAL3} -i {gt_file} -o {prefix}.astral.tre 2> {prefix}.astral.log")
    return f"{prefix}.astral.tre"

def nrf(stree_file, est_file):
    tns = dendropy.TaxonNamespace()
    s = dendropy.Tree.get(data=strip_species(open(stree_file).read()), schema="newick",
                          taxon_namespace=tns, rooting="force-unrooted")
    e = dendropy.Tree.get(path=est_file, schema="newick", taxon_namespace=tns, rooting="force-unrooted")
    s.encode_bipartitions(); e.encode_bipartitions()
    return treecompare.symmetric_difference(s, e) / (2 * (len(s.leaf_nodes()) - 3))

def strip_species(txt):
    return re.sub(r"([(,])(\d+):", r"\1t\2:", txt)

def main():
    rng = random.Random(581)
    results = []
    conditions = ["uniform40", (4, 0), (8, 0.6)]
    for rep in (1, 2):
        sfile = f"{P}/sp/{rep}/s_tree.trees"
        stree = dendropy.Tree.get(data=strip_species(open(sfile).read()), schema="newick")
        taxa = sorted(l.taxon.label for l in stree.leaf_node_iter())
        if not os.path.exists(f"{P}/data/{rep}/aln/g{NGENES}.json"):
            simulate_alignments(rep)
        for cond in conditions:
            cname = cond if isinstance(cond, str) else f"c{cond[0]}_b{cond[1]}"
            out = presence(stree, taxa, cond, rng)
            pres, sizes = out if isinstance(out, tuple) else (out, None)
            gts = gene_trees(rep, cname, pres)
            for kind, gt in gts.items():
                prefix = f"{P}/data/{rep}/{cname}/{kind}"
                D, N = internode_matrix(gt, taxa)
                off = ~np.eye(len(taxa), dtype=bool)
                row = {"rep": rep, "cond": cname, "gt": kind, "clades": sizes,
                       "density": float(np.mean(~np.isnan(D[off])))}
                trees = distance_methods(D, N, taxa, prefix)
                for variant, partial in (("qfull", False), ("qpart", True)):
                    Qk, wk, st = quartets(D, N, taxa, partial)
                    tre, size = run_wqfm(Qk, wk, taxa, f"{prefix}.{variant}")
                    trees[variant] = tre; row[variant + "_stats"] = st; row[variant + "_MB"] = size / 1e6
                trees["astral"] = run_astral(gt, prefix)
                row["nRF"] = {m: (round(nrf(sfile, f), 3) if f else "FAIL") for m, f in trees.items()}
                results.append(row); print(json.dumps(row), flush=True)
    json.dump({"results": results, "times": {k: [round(x, 3) for x in v] for k, v in TIMES.items()}},
              open(f"{P}/pilot_results.json", "w"), indent=1)
    for k, v in TIMES.items():
        print(f"{k:18s} n={len(v):5d} mean={np.mean(v):8.3f}s max={np.max(v):8.3f}s total={np.sum(v):8.1f}s")

if __name__ == "__main__":
    main()
