"""Realistic case study: nuclear loci of Upham et al. 2019 (Data S2), one mammal order at a time.

The mammal supermatrix was assembled from GenBank, so different studies sequenced different nuclear loci
for different species and some species pairs share no locus. Mitochondrial genes are left out because one
widely sequenced mitochondrial locus connects almost all species. RAG1a and RAG1b are two fragments of one
gene and are concatenated. Gene trees are estimated with FastTree (GTR+Gamma) from the alignments
restricted to the order. There is no reference tree, so methods are compared with each other (pairwise nRF;
nQD is too slow at this size) and by the families of two or more species that each tree recovers as
monophyletic. Trees are unrooted, so a family counts as monophyletic when it is one side of a split.

  python upham.py <Data_S2 parent dir> ORDER [ORDER ...]
"""
import glob, json, os, subprocess, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import metrics, onekp  # reuses matrix(), run_methods(), nrf(); its module-level argv parsing is harmless here

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.realpath(sys.argv[1]) + "/Data_S2_geneTree_files/GENE_TREE_alignments"
MITO = {"COI", "CYTB", "ND1", "ND2"}
MIN_TAXA = 4

def read_alignments(order):
    """{locus: {species: seq}} for the species of one order, and {species: family}."""
    out, family = {}, {}
    for f in sorted(glob.glob(f"{SRC}/*.phy")):
        g = f.split("zNumOK_")[1][:-4]
        if g in MITO:
            continue
        locus = "RAG1" if g.startswith("RAG1") else g
        for line in list(open(f))[1:]:
            fields = line.split()
            if len(fields) < 2:
                continue
            parts = fields[0].strip("_").split("__")
            if len(parts) > 2 and parts[2] == order:
                out.setdefault(locus, {}).setdefault(g, {})[parts[0]] = fields[1]
                family[parts[0]] = parts[1]
    alns = {}
    for locus, frags in out.items():  # concatenate fragments, padding species missing from one fragment
        lens = {g: len(next(iter(s.values()))) for g, s in frags.items()}
        species = sorted(set().union(*frags.values()))
        alns[locus] = {t: "".join(frags[g].get(t, "-" * lens[g]) for g in sorted(frags)) for t in species}
    alns = {k: v for k, v in alns.items() if len(v) >= MIN_TAXA}
    return alns, family

def monophyly(tree, taxa, families):
    """Families (two or more species) that are one side of a split of the tree, out of all such families."""
    if not metrics.ok(tree):
        return "FAIL"
    splits = metrics.read_splits(tree, taxa)
    full = frozenset(range(len(taxa)))
    mono = [f for f, S in families.items() if len(S) >= len(taxa) - 1 or S in splits or full - S in splits]
    return {"monophyletic": len(mono), "families": len(families), "not": sorted(set(families) - set(mono))}

def run(order):
    out = f"{HERE}/data/full/upham_{order}"
    os.makedirs(out, exist_ok=True)
    alns, family = read_alignments(order)
    taxa = sorted(set().union(*alns.values()))
    rename = {t: f"t{i:04d}" for i, t in enumerate(taxa)}
    trees = []
    t0 = time.time()
    for locus, aln in sorted(alns.items()):
        fa, tre = f"{out}/{locus}.fa", f"{out}/{locus}.tre"
        open(fa, "w").write("".join(f">{rename[t]}\n{s}\n" for t, s in sorted(aln.items())))
        subprocess.run(f"FastTree -nt -gtr -gamma -quiet '{fa}' > '{tre}'", shell=True, capture_output=True)
        trees.append(open(tre).read().strip())
    gf = f"{out}/genes.tre"
    open(gf, "w").write("\n".join(trees) + "\n")
    ids = [rename[t] for t in taxa]
    D, N = onekp.matrix(gf, ids)
    off = ~np.eye(len(ids), dtype=bool)
    per_taxon = [sum(t in a for a in alns.values()) for t in taxa]
    row = {"order": order, "taxa": len(taxa), "loci": {k: len(v) for k, v in sorted(alns.items())},
           "loci_per_taxon_median": float(np.median(per_taxon)), "one_locus_taxa": int(sum(x == 1 for x in per_taxon)),
           "missing_entries": int(np.isnan(D[off]).sum() // 2), "missing_frac": round(float(np.isnan(D[off]).mean()), 3),
           "fasttree_secs": round(time.time() - t0)}
    print(json.dumps(row), flush=True)
    found, secs = onekp.run_methods(gf, D, N, ids, f"{out}/m")
    row["secs"] = secs
    row["failed"] = [m for m, f in found.items() if not (f and os.path.exists(f) and os.path.getsize(f) > 0)]
    ok = [m for m in found if m not in row["failed"]]
    fams = {}
    for i, t in enumerate(taxa):
        fams.setdefault(family[t], set()).add(i)
    fams = {f: frozenset(S) for f, S in fams.items() if len(S) >= 2}
    row["monophyly"] = {m: monophyly(f, ids, fams) for m, f in found.items()}
    row["pairwise"] = {f"{a}|{b}": onekp.nrf(found[a], found[b], ids) for i, a in enumerate(ok) for b in ok[i + 1:]}
    json.dump(row, open(f"{HERE}/results/full/upham_{order}.json", "w"), indent=1)
    print(json.dumps({"order": order, "failed": row["failed"], "secs": secs,
                      "monophyletic": {m: v if v == "FAIL" else v["monophyletic"] for m, v in row["monophyly"].items()}}), flush=True)

if __name__ == "__main__":
    os.makedirs(f"{HERE}/results/full", exist_ok=True)
    for order in sys.argv[2:]:
        run(order)
