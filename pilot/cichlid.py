"""Realistic case study: Cichliformes from the GenBank-mined fish supermatrix of Rabosky et al. 2018.

Per-locus alignments are cut from final_alignment.phylip with final_alignment.partitions. The six
mitochondrial markers share one genealogy, so they are concatenated into a single locus. A taxon is kept
in a locus when it has at least MIN_BP non-gap sites; loci with fewer than MIN_TAXA taxa are dropped.
Gene trees come from FastTree (GTR+Gamma). The reference is the published RAxML supermatrix tree
(actinopt_12k_raxml.tre) restricted to the retained taxa. Missingness here is natural, not imposed.

  python cichlid.py <rabosky2018 dir> [order]
"""
import json, os, subprocess, sys, time
from multiprocessing import Pool
import numpy as np
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import onekp  # reuses matrix(), run_methods(), nrf(); its module-level argv parsing is harmless here

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.realpath(sys.argv[1])
ORDER = sys.argv[2] if len(sys.argv) > 2 else "Cichliformes"
OUT = f"{HERE}/data/fish_{ORDER}"
MITO = {"12s", "16s", "coi", "cytb", "nd2", "nd4"}
MIN_BP, MIN_TAXA = 100, 10

def subset_taxa():
    import csv
    rows = csv.DictReader(open(f"{SRC}/PFC_taxonomy.csv"))
    return {r["genus.species"].replace(" ", "_") for r in rows if r["order"] == ORDER}

def loci():
    parts = {}
    for line in open(f"{SRC}/final_alignment.partitions"):
        name, rng = line.split(",")[1].split("=")
        a, b = map(int, rng.split("-"))
        parts[name.strip()] = (a - 1, b)
    want = subset_taxa()
    seqs = {}
    with open(f"{SRC}/final_alignment.phylip") as f:
        next(f)
        for line in f:
            name, seq = line.split()
            if name in want:
                seqs[name] = seq
    groups = {"mt": [p for p in parts if p in MITO]} | {p: [p] for p in parts if p not in MITO}
    out = {}
    for locus, members in groups.items():
        aln = {}
        for t, s in seqs.items():
            piece = "".join(s[parts[m][0]:parts[m][1]] for m in members)
            if sum(c not in "-?Nn" for c in piece) >= MIN_BP:
                aln[t] = piece
        if len(aln) >= MIN_TAXA:
            out[locus] = aln
    return out, len(want), len(seqs)

def fasttree(args):
    locus, path = args
    tre = path.replace(".fa", ".tre")
    if not os.path.exists(tre) or os.path.getsize(tre) == 0:
        subprocess.run(f"FastTree -nt -gtr -gamma -quiet '{path}' > '{tre}'", shell=True, capture_output=True)
    return tre

def main():
    os.makedirs(OUT, exist_ok=True)
    alns, n_order, n_seq = loci()
    taxa = sorted(set().union(*alns.values()))
    rename = {t: f"t{i:04d}" for i, t in enumerate(taxa)}
    jobs = []
    for locus, aln in alns.items():
        path = f"{OUT}/{locus}.fa"
        open(path, "w").write("".join(f">{rename[t]}\n{s}\n" for t, s in sorted(aln.items())))
        jobs.append((locus, path))
    t0 = time.time()
    with Pool(8) as pool:
        tres = pool.map(fasttree, jobs)
    gt_secs = round(time.time() - t0)
    gf = f"{OUT}/genes.tre"
    open(gf, "w").write("".join(open(t).read().strip() + "\n" for t in tres))
    ids = [rename[t] for t in taxa]

    ref = dendropy.Tree.get(path=f"{SRC}/actinopt_12k_raxml.tre", schema="newick", preserve_underscores=True,
                            rooting="force-unrooted")
    ref.retain_taxa_with_labels(set(taxa))
    for leaf in ref.leaf_node_iter():
        leaf.taxon.label = rename[leaf.taxon.label]
    ref_file = f"{OUT}/reference.tre"
    open(ref_file, "w").write(onekp.clean(ref) + "\n")

    D, N = onekp.matrix(gf, ids)
    off = ~np.eye(len(ids), dtype=bool)
    per_taxon = [sum(t in a for a in alns.values()) for t in taxa]
    row = {"order": ORDER, "taxa_in_order": n_order, "taxa_in_supermatrix": n_seq, "taxa_used": len(taxa),
           "loci": {k: len(v) for k, v in alns.items()},
           "loci_per_taxon": {"median": float(np.median(per_taxon)), "one_locus": int(sum(x == 1 for x in per_taxon))},
           "missing_entries": int(np.isnan(D[off]).sum() // 2), "missing_frac": round(float(np.isnan(D[off]).mean()), 3),
           "taxa_in_reference": len(ref.leaf_nodes()), "fasttree_secs": gt_secs}
    print(json.dumps(row), flush=True)

    t0 = time.time()
    trees, secs = onekp.run_methods(gf, D, N, ids, f"{OUT}/m")
    secs["all"] = round(time.time() - t0)
    row["secs"] = secs
    row["vs_reference"] = {m: onekp.nrf(f, ref_file, ids) for m, f in trees.items()}
    ms = [m for m, f in trees.items() if f and os.path.exists(f) and os.path.getsize(f) > 0]
    row["pairwise"] = {f"{a}|{b}": onekp.nrf(trees[a], trees[b], ids) for i, a in enumerate(ms) for b in ms[i + 1:]}
    json.dump(row, open(f"{HERE}/results/fish_{ORDER}.json", "w"), indent=1)
    print(json.dumps({"vs_reference": row["vs_reference"], "secs": secs}), flush=True)

if __name__ == "__main__":
    main()
