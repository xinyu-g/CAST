"""Gene tree estimation from fragmentary sequences: do distance methods with missing entries compete with ML?

Within one gene, each study sequenced its own window of the 500 sites for one group of taxa (groups
cut from the species tree as in grid.cut_groups; windows do not overlap). Backbone taxa (2 per group,
or a fraction b of each group) are full length. Pairs sharing fewer than MIN_SHARED sites, or with a
saturated p-distance, have no Jukes-Cantor distance. Methods are scored against the true gene tree.
"""
import glob, json, os, random, subprocess, sys
from multiprocessing import Pool
import numpy as np
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid, pilot, qmethod as qm, test_bridge as tb, corrected as co

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = f"{HERE}/data/frag"
MIN_SHARED = 10
SETTINGS = [(2, 0), (2, 0.3), (3, 0), (3, 0.3)]
R_SCRIPT = r"""
suppressMessages(library(ape))
a <- commandArgs(TRUE); pre <- a[1]
rd <- function(f) as.matrix(read.csv(f, row.names=1, check.names=FALSE))
D <- rd(paste0(pre, ".D.csv")); V <- rd(paste0(pre, ".V.csv"))
save <- function(tr, name) if (!is.null(tr)) write.tree(tr, paste0(pre, ".", name, ".tre"))
try1 <- function(expr) tryCatch(expr, error=function(e) NULL)
b <- try1(bionjs(D)); save(b, "bionjs")
save(try1(njs(D)), "njs"); save(try1(mvrs(D, V)), "mvrs")
start <- b
if (is.null(start)) {  # fall back to average linkage with missing entries set to the largest distance
  F <- D; F[is.na(F)] <- max(D, na.rm=TRUE)
  start <- as.phylo(hclust(as.dist(F), method="average"))
}
T <- cophenetic(start)[rownames(D), colnames(D)]
miss <- is.na(D); obs <- !miss & row(D) != col(D)
fit <- lm(D[obs] ~ T[obs])
for (v in c("raw", "cal")) {
  C <- D
  C[miss] <- if (v == "raw") T[miss] else coef(fit)[1] + coef(fit)[2] * T[miss]
  C[C < 0] <- 0; diag(C) <- 0
  save(try1(fastme.bal(C, nni=TRUE, spr=TRUE)), paste0("fill_", v))
}
"""

def jc_distances(seqs, taxa):
    code = {"A": 0, "C": 1, "G": 2, "T": 3}
    X = np.array([[code.get(c, -1) for c in seqs[t]] for t in taxa])
    have = X >= 0
    shared = have.astype(np.int32) @ have.T.astype(np.int32)
    diff = np.zeros_like(shared)
    for s in range(4):
        m = (X == s).astype(np.int32)
        diff += m @ m.T
    diff = shared - diff  # sites where both are present but differ
    with np.errstate(invalid="ignore", divide="ignore"):
        p = diff / shared
        d = -0.75 * np.log(1 - 4 * p / 3)
    D = np.where((shared >= MIN_SHARED) & (p < 0.75), d, np.nan)
    np.fill_diagonal(D, 0.0)
    return D, shared.astype(float)

def run_one(args):
    try:
        return _run_one(args)
    except Exception as e:  # record the failure instead of stopping the whole pool
        ils, rep, g, (c, b) = args
        return {"ils": ils, "rep": rep, "gene": g, "c": c, "b": b, "error": repr(e)}

def _run_one(args):
    ils, rep, g, (c, b) = args
    sfile = grid.species_tree_file(ils, rep)
    stree = dendropy.Tree.get(data=pilot.strip_species(open(sfile).read()), schema="newick")
    taxa = sorted(l.taxon.label for l in stree.leaf_node_iter())
    rng = random.Random(f"frag-{ils}-{rep}-{g}-{c}-{b}")
    groups = [sorted(S) for S in grid.cut_groups(stree, c)]
    backbone = set()
    for S in groups:
        k = 2 if b == 0 else max(2, round(b * len(S)))
        backbone |= set(rng.sample(S, min(k, len(S))))
    seqs = json.load(open(f"{HERE}/data/{ils}_{rep}/aln/g{g}.json"))
    L = len(next(iter(seqs.values())))
    bounds = np.linspace(0, L, len(groups) + 1).astype(int)
    frag = {}
    for w, S in enumerate(groups):
        for t in S:
            s = seqs[t]
            frag[t] = s if t in backbone else "-" * bounds[w] + s[bounds[w]:bounds[w + 1]] + "-" * (L - bounds[w + 1])
    pre = f"{OUT}/{ils}_{rep}_g{g}_c{c}_b{b}"
    truth = f"{HERE}/data/{ils}_{rep}/aln/g{g}.tre"
    D, shared = jc_distances(frag, taxa)
    V = np.where(np.isnan(D), np.nan, (D ** 2 + 1e-4) / np.maximum(shared, 1))  # variance falls with overlap
    np.fill_diagonal(V, 0)
    co.write_csv(pre + ".D.csv", D, taxa); co.write_csv(pre + ".V.csv", V, taxa)
    rs = f"{HERE}/frag_methods.R"
    if not os.path.exists(rs):
        open(rs, "w").write(R_SCRIPT)
    for f in glob.glob(pre + ".*.tre"):
        os.remove(f)
    subprocess.run(["Rscript", rs, pre], capture_output=True)
    open(pre + ".frag.fa", "w").write("".join(f">{t}\n{frag[t]}\n" for t in taxa))
    open(pre + ".full.fa", "w").write("".join(f">{t}\n{seqs[t]}\n" for t in taxa))
    for name, fa in (("fasttree", pre + ".frag.fa"), ("fasttree_full", pre + ".full.fa")):
        subprocess.run(f"FastTree -nt -gtr -gamma -quiet {fa} > {pre}.{name}.tre", shell=True, capture_output=True)
    jobs = {}
    for name, kw in (("q_full", {}), ("q_part", {"partial": True, "tol": 0.25, "partial_weight": 1.0})):
        Q, topo, w, _ = qm.quartets(D, shared / 100, **kw)
        jobs[name] = (Q, topo, w, f"{pre}.{name}.tre")
    qm.run_wqmc_batch(jobs, taxa)
    off = ~np.eye(len(taxa), dtype=bool)
    row = {"ils": ils, "rep": rep, "gene": g, "c": c, "b": b,
           "missing_entries": float(np.isnan(D[off]).mean()),
           "frag_sites_missing": float(np.mean([s.count("-") for s in frag.values()]) / L)}
    for name in ("njs", "bionjs", "mvrs", "fill_raw", "fill_cal", "q_full", "q_part", "fasttree", "fasttree_full"):
        f = f"{pre}.{name}.tre"
        row[name] = tb.score(truth, f)["nRF"] if os.path.exists(f) and os.path.getsize(f) > 0 else "FAIL"
    return row

def main():
    os.makedirs(OUT, exist_ok=True)
    jobs = [(ils, rep, g, s) for ils in ("mod", "high") for rep in range(4, 9) for g in range(1, 11) for s in SETTINGS]
    if len(sys.argv) > 1:
        jobs = jobs[: int(sys.argv[1])]
    with Pool(8) as pool:
        rows = pool.map(run_one, jobs)
    json.dump(rows, open(f"{HERE}/results/frag.json", "w"), indent=1)

if __name__ == "__main__":
    main()
