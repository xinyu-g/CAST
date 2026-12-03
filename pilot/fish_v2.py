"""Fish case study, revived (2026-11-15): nuclear loci only from the Rabosky et al. 2018 supermatrix.

The 2026-10 pilot (cichlid.py) merged the six mitochondrial markers into one locus that covered 726 of 750
Cichliformes taxa, so only 4.5% of the matrix was missing and the data said little about incompleteness. Here the
mitochondrial markers are dropped. A taxon is kept when it has at least MIN_BP non-gap sites in at least one
nuclear locus; loci with fewer than MIN_TAXA taxa are dropped. Gene trees: FastTree GTR+Gamma.

Orders (chosen 2026-11-15 from a scan of nuclear coverage and families): Cichliformes (the pilot's order; a single
family, so only genera are checked), Perciformes, Pleuronectiformes and Cyprinodontiformes (9-31 families with two
or more sampled species, 39-51% of pairs missing).

No true tree exists. References, as in upham.py:
  - family and genus monophyly from PFC_taxonomy.csv (groups with >= 2 sampled species; unrooted, so a group counts
    when it is one side of a split);
  - nRF to the published RAxML supermatrix tree (actinopt_12k_raxml.tre) restricted to the retained taxa. That tree
    was built from the same alignment including the mitochondrial markers, so it is not independent of the data.

Methods: NJ*, BioNJ*, MVR*, released / modified / calibrated ASTRID-2, ASTRAL-III, ASTRAL-IV, Asteroid -r 10
(onekp.run_methods), the triangle fill + FastME, and two-start CAST (cast.py: ASTRID-SP, one-round ASTRID-Cal,
CAST-SP, CAST-Cal, CAST). The matrix is the fixed onekp.matrix (degree-2 root collapsed).

  python fish_v2.py <rabosky2018 dir> [ORDER ...]  ->  data/full/fish_<ORDER>_nuc/, results/full/fish_v2_<ORDER>.json
"""
import csv, json, os, subprocess, sys, time
from multiprocessing import Pool
import numpy as np
import dendropy
SRC = os.path.realpath(sys.argv[1])
ORDERS = sys.argv[2:] or ["Cichliformes", "Perciformes", "Pleuronectiformes", "Cyprinodontiformes"]
sys.argv = sys.argv[:1] + ["/nonexistent", "1"]  # onekp parses argv at import
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import onekp, metrics, upham, cast, tree_free as tf

HERE = os.path.dirname(os.path.abspath(__file__))
ASTRAL4 = os.path.join(os.path.dirname(sys.executable), "astral4")
MITO = {"12s", "16s", "coi", "cytb", "nd2", "nd4"}
MIN_BP, MIN_TAXA = 100, 10


def taxonomy():
    return {r["genus.species"].replace(" ", "_"): r for r in csv.DictReader(open(f"{SRC}/PFC_taxonomy.csv"))}


def nuclear_loci(order, tax):
    parts = {}
    for line in open(f"{SRC}/final_alignment.partitions"):
        name, rng = line.split(",")[1].split("=")
        a, b = map(int, rng.split("-"))
        parts[name.strip()] = (a - 1, b)
    want = {t for t, r in tax.items() if r["order"] == order}
    seqs = {}
    with open(f"{SRC}/final_alignment.phylip") as f:
        next(f)
        for line in f:
            name, seq = line.split()
            if name in want:
                seqs[name] = seq
    out = {}
    for p in (p for p in parts if p not in MITO):
        aln = {t: s[parts[p][0]:parts[p][1]] for t, s in seqs.items()
               if sum(c not in "-?Nn" for c in s[parts[p][0]:parts[p][1]]) >= MIN_BP}
        if len(aln) >= MIN_TAXA:
            out[p] = aln
    return out, len(want), len(seqs)


def fasttree(path):
    tre = path.replace(".fa", ".tre")
    if not metrics.ok(tre):
        subprocess.run(f"FastTree -nt -gtr -gamma -quiet '{path}' > '{tre}'", shell=True, capture_output=True)
    return tre


def groups(taxa, tax, rank):
    g = {}
    for i, t in enumerate(taxa):
        g.setdefault(tax[t][rank], set()).add(i)
    return {k: frozenset(S) for k, S in g.items() if len(S) >= 2}


def run(order, tax):
    d = f"{HERE}/data/full/fish_{order}_nuc"
    os.makedirs(d, exist_ok=True)
    alns, n_order, n_seq = nuclear_loci(order, tax)
    taxa = sorted(set().union(*alns.values()))
    ids = [f"t{i:04d}" for i in range(len(taxa))]
    rename = dict(zip(taxa, ids))
    paths = []
    for locus, aln in sorted(alns.items()):
        p = f"{d}/{locus}.fa"
        open(p, "w").write("".join(f">{rename[t]}\n{s}\n" for t, s in sorted(aln.items())))
        paths.append(p)
    t0 = time.time()
    with Pool(4) as pool:
        tres = pool.map(fasttree, paths)
    gf = f"{d}/genes.tre"
    open(gf, "w").write("".join(open(t).read().strip() + "\n" for t in tres))
    json.dump(rename, open(f"{d}/taxa.json", "w"), indent=0)

    ref = dendropy.Tree.get(path=f"{SRC}/actinopt_12k_raxml.tre", schema="newick", preserve_underscores=True,
                            rooting="force-unrooted")
    ref.retain_taxa_with_labels(set(taxa))
    for leaf in ref.leaf_node_iter():
        leaf.taxon.label = rename[leaf.taxon.label]
    ref_file = f"{d}/reference.tre"
    open(ref_file, "w").write(onekp.clean(ref) + "\n")

    D, N = onekp.matrix(gf, ids)
    off = ~np.eye(len(ids), dtype=bool)
    per_taxon = [sum(t in a for a in alns.values()) for t in taxa]
    row = {"order": order, "taxa_in_order": n_order, "taxa_in_supermatrix": n_seq, "taxa_used": len(taxa),
           "loci": {k: len(v) for k, v in sorted(alns.items())},
           "loci_per_taxon": {"median": float(np.median(per_taxon)), "one_locus": int(sum(x == 1 for x in per_taxon))},
           "missing_frac": round(float(np.isnan(D[off]).mean()), 3), "fasttree_secs": round(time.time() - t0),
           "taxa_in_reference": len(ref.leaf_nodes())}
    print(json.dumps(row), flush=True)

    pre = f"{d}/m"
    trees, secs = onekp.run_methods(gf, D, N, ids, pre)
    for m in ("calpy", "calfill", "twostage"):  # superseded by the one-round ASTRID-Cal and two-start CAST below
        trees.pop(m, None); secs.pop(m, None)
    t = time.time()
    subprocess.run([ASTRAL4, "-t", "1", "-i", gf, "-o", f"{pre}.astral4.tre"], capture_output=True)
    trees["astral4"], secs["astral4"] = f"{pre}.astral4.tre", round(time.time() - t, 2)
    Dz = D.copy()
    np.fill_diagonal(Dz, 0)
    t = time.time()
    F, fb = tf.triangle_fill(D)  # as in njm_clade_extra.py
    trees["tri"], secs["tri"] = tf.fastme(F, ids, f"{pre}.tri"), round(time.time() - t, 2)
    row["tri_fallback_pairs"] = int(fb)
    score = {}
    for s, fill in (("sp", lambda: cast.sp_fill(Dz)), ("cal", lambda: cast.cal_fill(Dz, ids, f"{pre}.cal"))):
        t = time.time()
        start = tf.fastme(fill(), ids, f"{pre}.astrid_{s}")
        trees[f"astrid_{s}"], secs[f"astrid_{s}"] = start, round(time.time() - t, 2)
        if start:
            t = time.time()
            trees[f"cast_{s}"], score[s] = cast.asteroid(gf, start, f"{pre}.cast_{s}")
            secs[f"cast_{s}"] = round(time.time() - t, 2)
    if score:
        row["cast_pick"] = max(sorted(score), key=score.get)  # "cal" first, so a tie goes to CAST-Cal
        trees["cast"] = trees[f"cast_{row['cast_pick']}"]
        row["asteroid_score"] = score | {"asteroid": float(open(f"{pre}.asteroid.scores.txt").read().split()[0])}
    row["secs"] = secs
    fams, gens = groups(taxa, tax, "family"), groups(taxa, tax, "genus")
    row["groups"] = {"families": len(fams), "genera": len(gens)}
    row["family_monophyly"] = {m: upham.monophyly(f, ids, fams) for m, f in trees.items()} if fams else {}
    row["genus_monophyly"] = {m: upham.monophyly(f, ids, gens) for m, f in trees.items()}
    row["reference"] = {"family": upham.monophyly(ref_file, ids, fams) if fams else None,
                        "genus": upham.monophyly(ref_file, ids, gens)}
    row["nrf_to_reference"] = {m: onekp.nrf(f, ref_file, ids) for m, f in trees.items()}
    row["nrf_to_astral"] = {m: onekp.nrf(f, trees["astral"], ids) for m, f in trees.items() if m != "astral"}
    json.dump(row, open(f"{HERE}/results/full/fish_v2_{order}.json", "w"), indent=1)
    cnt = lambda v: v if v in ("FAIL", None) else v["monophyletic"]
    print(json.dumps({"order": order, "missing_frac": row["missing_frac"], "cast_pick": row.get("cast_pick"),
                      "family": {m: cnt(v) for m, v in row["family_monophyly"].items()},
                      "genus": {m: cnt(v) for m, v in row["genus_monophyly"].items()},
                      "nrf_to_reference": row["nrf_to_reference"]}), flush=True)
    return row


if __name__ == "__main__":
    tax = taxonomy()
    for o in ORDERS:
        run(o, tax)
