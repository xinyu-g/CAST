"""Extra baselines suggested by Criscuolo & Gascuel (2008) and ape 3.0 (Popescu et al. 2012).

On every evaluation dataset (replicates 4-13):
  mvrs_d2    MVR* with variance D^2 / N (N = gene trees behind the entry)
  mvrs_emp   MVR* with the empirical variance of the gene-tree distances / N
  sdm_mvrs   SDM consensus of the per-study ASTRID matrices (weights = genes x sites), then MVR*
             with SDM's variances; sdm_bionjs uses BioNJ* on the same consensus
  add_fme    four-point completion (ape::additive), then FastME with NNI and SPR
SDM needs study membership, so it runs only on study-combination conditions.
"""
import glob, json, os, random, subprocess, sys
from multiprocessing import Pool
import numpy as np
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid, pilot, corrected as co, test_bridge as tb, block_merge as bm

HERE = os.path.dirname(os.path.abspath(__file__))
R_SCRIPT = r"""
suppressMessages(library(ape))
a <- commandArgs(TRUE); out <- a[1]; nstudy <- as.integer(a[2])
rd <- function(f) as.matrix(read.csv(f, row.names=1, check.names=FALSE))
D <- rd(paste0(out, ".D.csv")); V2 <- rd(paste0(out, ".V2.csv")); VE <- rd(paste0(out, ".VE.csv"))
save <- function(tr, name) if (!is.null(tr)) write.tree(tr, paste0(out, ".", name, ".tre"))
try1 <- function(expr) tryCatch(expr, error=function(e) NULL)
save(try1(mvrs(D, V2)), "mvrs_d2")
save(try1(mvrs(D, VE)), "mvrs_emp")
# SKIP_ADD is set by extras.py after additive() ran past its time limit on this matrix
if (Sys.getenv("SKIP_ADD") == "") {
A <- try1(additive(D))
if (!is.null(A)) dimnames(A) <- dimnames(D)  # additive() drops the taxon names
# four-point completion can blow up on noisy matrices with large missing blocks (values far below 0);
# FastME then segfaults, so treat out-of-range completions as failures
ok <- !is.null(A) && !anyNA(A) && min(A) >= 0 && max(A) <= 2 * max(D, na.rm=TRUE)
writeLines(if (is.null(A)) "error" else if (ok) "ok" else "out_of_range", paste0(out, ".add_status.txt"))
if (ok) save(try1(fastme.bal(A, nni=TRUE, spr=TRUE)), "add_fme")
}
if (nstudy > 1) {
  mats <- lapply(seq_len(nstudy), function(k) rd(paste0(out, ".S", k, ".csv")))
  w <- as.numeric(readLines(paste0(out, ".Sw.txt")))
  r <- try1(do.call(SDM, c(mats, as.list(w))))
  if (!is.null(r)) tryCatch({
    Dc <- r[[1]]; Vc <- r[[2]]
    Dc <- Dc[rownames(D), colnames(D)]; Vc <- Vc[rownames(D), colnames(D)]  # errors if SDM lost a taxon
    save(try1(mvrs(Dc, Vc)), "sdm_mvrs")
    save(try1(bionjs(Dc)), "sdm_bionjs")
  }, error=function(e) NULL)
}
"""

def study_of_lines(ils, rep, cond, kind, taxa, stree):
    """Block name ('backbone' or 'studyK') for each line of the gene-tree file, as in block_merge."""
    pres, _ = grid.presence(stree, taxa, bm.parse_cond(cond), random.Random(f"{ils}-{rep}-{cond}"))
    kept = [g for g, keep in pres.items() if len(keep) >= 4]
    k = bm.parse_cond(cond)[0]
    return ["backbone" if g < pilot.BACKBONE_GENES else f"study{(g - pilot.BACKBONE_GENES) % k}" for g in kept]

def complete_block(M, taxa):
    """Drop taxa until the block matrix has no missing entries (SDM needs complete source matrices)."""
    keep = list(range(len(taxa)))
    while True:
        sub = M[np.ix_(keep, keep)]
        bad = np.isnan(sub).sum(axis=1)
        if bad.max() == 0:
            return [taxa[i] for i in keep], sub
        keep.pop(int(np.argmax(bad)))

def run_one(path):
    r = json.load(open(path))
    ils, rep, cond, kind = r["ils"], r["rep"], r["cond"], r["gt"]
    sfile = grid.species_tree_file(ils, rep)
    stree = dendropy.Tree.get(data=pilot.strip_species(open(sfile).read()), schema="newick")
    taxa = sorted(l.taxon.label for l in stree.leaf_node_iter())
    base = f"{HERE}/data/{ils}_{rep}/{cond}"
    out = f"{base}/b2_{kind}"
    G, P = co.gene_matrices(f"{base}/{kind}.tre", taxa)
    D = co.average(G)
    N = (~np.isnan(G)).sum(axis=0).astype(float)
    with np.errstate(invalid="ignore", divide="ignore"):
        V2 = np.where(N > 0, D ** 2 / np.maximum(N, 1), np.nan)
        var = np.nanvar(G, axis=0, ddof=1) if len(G) > 1 else np.full_like(D, np.nan)
        VE = np.where(N > 1, var / np.maximum(N, 1), np.nan)
    fallback = np.nanmedian(VE[N > 1]) if np.any(N > 1) else 1.0
    VE = np.where((N > 0) & ~(VE > 0), fallback, VE)  # single-gene or zero-variance entries
    for M in (V2, VE):
        np.fill_diagonal(M, 0)
    co.write_csv(out + ".D.csv", D, taxa)
    co.write_csv(out + ".V2.csv", V2, taxa)
    co.write_csv(out + ".VE.csv", VE, taxa)
    nstudy = 0
    if cond.startswith("c"):
        labels = study_of_lines(ils, rep, cond, kind, taxa, stree)
        assert len(labels) == len(G)
        weights = []
        for name in sorted(set(labels)):
            sel = np.array([l == name for l in labels])
            present = P[sel].any(axis=0)
            names = [t for t, p in zip(taxa, present) if p]
            ix = [taxa.index(t) for t in names]
            Mb = co.average(G[sel])[np.ix_(ix, ix)]
            names, Mb = complete_block(Mb, names)
            if len(names) < 4:
                continue
            nstudy += 1
            co.write_csv(f"{out}.S{nstudy}.csv", Mb, names)
            weights.append(int(sel.sum()) * pilot.NSITES)
        open(out + ".Sw.txt", "w").write("\n".join(map(str, weights)) + "\n")
    rs = f"{HERE}/baselines2.R"
    if not os.path.exists(rs):
        open(rs, "w").write(R_SCRIPT)
    for f in glob.glob(out + ".*.tre"):
        os.remove(f)
    subprocess.run(["Rscript", rs, out, str(nstudy)], capture_output=True)
    sc = lambda name: (tb.score(sfile, f"{out}.{name}.tre")["nRF"] if os.path.exists(f"{out}.{name}.tre") else "FAIL")
    row = {k: r[k] for k in ("ils", "rep", "cond", "gt", "density")}
    row["new"] = {name: sc(name) for name in ("mvrs_d2", "mvrs_emp", "add_fme", "sdm_mvrs", "sdm_bionjs")}
    if nstudy <= 1:
        row["new"].pop("sdm_mvrs"); row["new"].pop("sdm_bionjs")
    row["ref"] = {m: (v["nRF"] if v != "FAIL" else "FAIL") for m, v in r["score"].items()
                  if m in ("astral", "calfill", "astrid2cal", "astrid2p", "bionjs", "mvrs")}
    return row

def main():
    paths = [p for p in sorted(glob.glob(f"{HERE}/results/grid/*.json")) if json.load(open(p))["rep"] >= 4
             and not os.path.basename(p).split("_")[2].startswith("nute")]
    if len(sys.argv) > 1:
        paths = paths[: int(sys.argv[1])]
    with Pool(8) as pool:
        rows = pool.map(run_one, paths)
    json.dump(rows, open(f"{HERE}/results/baselines2.json", "w"), indent=1)

if __name__ == "__main__":
    main()
