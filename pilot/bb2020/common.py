"""Shared pieces for the Bhattacharjee & Bayzid 2020 (B&B) reproduction on ASTRAL-II 201 taxa.

Matrices follow the paper's block missingness: block 1 (genes 1..g) and block 2 (genes g+1..2g) of a
replicate are concatenated, block 1 is deleted from n1 taxa and block 2 from a disjoint set of n2 taxa, so the
n1*n2 pairs across the two sets share no sites. g = 1 is the literal reading (one gene each); the paper does
not say how much sequence it used, so g is a parameter. Distances are TN93 with pairwise deletion and global base frequencies, as in ape::dist.dna.
"""
import os, subprocess
import numpy as np

HERE = os.path.dirname(os.path.realpath(__file__))
PILOT = os.path.dirname(HERE)
PROJ = os.path.dirname(PILOT)
S201 = os.path.join(PROJ, "downloads", "simdata", "astral2_S201")
COND = "model.200.500000.0.000001"
LEVELS = {400: (20, 20), 1024: (32, 32), 2500: (50, 50), 5625: (75, 75), 10100: (101, 100)}

def read_genes(rep, k=2, cond=COND):
    """First k PHYLIP blocks of all-genes.phylip: (taxa sorted numerically, [n x L_g uint8 arrays of ASCII codes]).
    Blocks list taxa in different orders, so rows are reordered to the common taxon order."""
    path = os.path.join(S201, "alignments", cond, rep, "all-genes.phylip")
    genes, taxa = [], None
    with open(path) as f:
        while len(genes) < k:
            line = f.readline()
            while not line.strip():
                line = f.readline()
            ntax, _ = map(int, line.split())
            names, seqs = [], []
            for _ in range(ntax):
                nm, sq = f.readline().split()
                names.append(nm); seqs.append(sq)
            if taxa is None:
                taxa = sorted(names, key=int)
            assert sorted(names) == sorted(taxa), "taxon sets differ between genes"
            order = {nm: i for i, nm in enumerate(names)}
            seqs = [seqs[order[t]] for t in taxa]  # rows in one fixed taxon order for every gene
            genes.append(np.frombuffer("".join(seqs).encode(), dtype=np.uint8).reshape(ntax, -1).copy())
    return taxa, genes

def block_mask(n, n1, n2, seed):
    """Disjoint taxon index sets that lose gene 1 and gene 2."""
    rng = np.random.default_rng(seed)
    perm = rng.permutation(n)
    return np.sort(perm[:n1]), np.sort(perm[n1:n1 + n2])

def build_alignment(genes, drop1, drop2, g=1):
    assert len(genes) >= 2 * g
    g1, g2 = np.hstack(genes[:g]), np.hstack(genes[g:2 * g])
    g1[drop1] = ord("-"); g2[drop2] = ord("-")
    return np.hstack([g1, g2])

def tn93(aln):
    """TN93 distances with pairwise deletion; base frequencies from all non-gap characters (ape's base.freq).
    Pairs with no shared sites, or whose log argument is <= 0, are NaN."""
    X = {b: (aln == ord(b)).astype(np.float64) for b in "ACGT"}
    tot = sum(X[b].sum() for b in "ACGT")
    pi = {b: X[b].sum() / tot for b in "ACGT"}
    C = {(a, b): X[a] @ X[b].T for a in "ACGT" for b in "ACGT"}
    L = sum(C.values())
    P1 = (C["A", "G"] + C["G", "A"]) / np.maximum(L, 1)
    P2 = (C["C", "T"] + C["T", "C"]) / np.maximum(L, 1)
    Q = sum(C[a, b] for a in "AG" for b in "CT") + sum(C[a, b] for a in "CT" for b in "AG")
    Q = Q / np.maximum(L, 1)
    gR, gY = pi["A"] + pi["G"], pi["C"] + pi["T"]
    k1, k2 = 2 * pi["A"] * pi["G"], 2 * pi["C"] * pi["T"]
    k3 = 2 * (gR * gY - pi["A"] * pi["G"] * gY / gR - pi["C"] * pi["T"] * gR / gY)
    with np.errstate(divide="ignore", invalid="ignore"):
        w1 = 1 - P1 / k1 * gR - Q / (2 * gR)  # ape: 1 - P1/(2 piA piG / gR) - Q/(2 gR)
        w2 = 1 - P2 / k2 * gY - Q / (2 * gY)
        w3 = 1 - Q / (2 * gR * gY)
        D = -k1 / gR * np.log(w1) - k2 / gY * np.log(w2) - k3 * np.log(w3)
    D[(L == 0) | (w1 <= 0) | (w2 <= 0) | (w3 <= 0)] = np.nan
    np.fill_diagonal(D, 0.0)
    return D

def write_matrix_csv(D, taxa, path):
    import csv
    with open(path, "w", newline="") as f:
        w = csv.writer(f); w.writerow([""] + taxa)
        for t, row in zip(taxa, D):
            w.writerow([t] + ["NA" if np.isnan(x) else repr(float(x)) for x in row])

FASTME_R = r"""
suppressMessages(library(ape))
a <- commandArgs(TRUE); D <- as.matrix(read.csv(a[1], row.names=1, check.names=FALSE))
t0 <- proc.time()[3]; tr <- fastme.bal(D, nni=TRUE, spr=TRUE)
write.tree(tr, a[2]); cat(proc.time()[3] - t0, "\n")
"""

def fastme(D, taxa, prefix):
    """FastME balanced + NNI + SPR on a complete matrix (ape), as the pilot does."""
    assert not np.isnan(D).any()
    write_matrix_csv(D, taxa, prefix + ".D.csv")
    rs = os.path.join(HERE, "fastme.R")
    if not os.path.exists(rs) or open(rs).read() != FASTME_R:
        open(rs, "w").write(FASTME_R)
    r = subprocess.run(["Rscript", rs, prefix + ".D.csv", prefix + ".tre"], capture_output=True, text=True, check=True)
    return prefix + ".tre", float(r.stdout.split()[-1])

def species_tree(rep, cond=COND):
    return os.path.join(S201, "extracted", cond, rep, "s_tree.trees")
