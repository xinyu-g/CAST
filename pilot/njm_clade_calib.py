"""Step 1 for the clade-based deletion variants (2026-11-09): calibrate missingness, no methods run.

Clade-based deletion as in Nute et al. (2018): each clade gene keeps one clade of the species tree, drawn uniformly
from the clades with 5 to cap * n taxa. Four variants, all without complete genes:
  none   clade genes only (expected to leave the two sides of the ingroup root unconnected)
  B      20% backbone genes (2 taxa from each of the 8 groups of grid.cut_groups at c = 8), 80% clade genes
  O      clade genes, each with 2 random taxa from the sister clade of its chosen clade
  OB     both
Dropout 0.1 within each gene, 200 genes, the 20 NJMerge species trees. A pair is observed if both taxa are in a gene
with at least 4 taxa. Reports the fraction of undefined off-diagonal entries and the number of connected components of
the graph of observed pairs.

  python njm_clade_calib.py <NJMerge dir containing gene-trees/>   ->  results/full/njm_clade_calib.json
"""
import json, os, random, sys
import numpy as np
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid

HERE = os.path.dirname(os.path.abspath(__file__))
NGENES, BACKBONE_FRAC, DROPOUT, MIN_CLADE = 200, 0.2, 0.1, 5
CAPS = (0.92, 0.75, 0.5, 0.35, 0.25, 0.15, 0.1)
VARIANTS = ("none", "B", "O", "OB")


def species_tree(src, ils, rep):
    t = dendropy.Tree.get(path=f"{src}/100tax-3000gen-{ils}/{rep:02d}/true-species.tre", schema="newick",
                          rooting="force-rooted")
    for x in t.taxon_namespace:
        x.label = f"t{int(x.label):03d}"
    return t


def presence(stree, variant, cap, rng):
    taxa = sorted(l.taxon.label for l in stree.leaf_node_iter())
    n = len(taxa)
    clades = [nd for nd in stree.preorder_node_iter() if MIN_CLADE <= len(nd.leaf_nodes()) <= round(cap * n)]
    backbone = set()
    for S in grid.cut_groups(stree, 8):
        backbone |= set(rng.sample(sorted(S), 2))
    nb = round(BACKBONE_FRAC * NGENES) if "B" in variant else 0
    pres = []
    for g in range(NGENES):
        if g < nb:
            study = set(backbone)
        else:
            nd = rng.choice(clades)
            study = {l.taxon.label for l in nd.leaf_nodes()}
            if "O" in variant:
                sis = sorted(l.taxon.label for s in nd.sister_nodes() for l in s.leaf_nodes())
                study |= set(rng.sample(sis, min(2, len(sis))))
        pres.append({t for t in sorted(study) if rng.random() >= DROPOUT})
    return taxa, pres


def measure(taxa, pres):
    idx = {t: i for i, t in enumerate(taxa)}
    n = len(taxa)
    O = np.zeros((n, n), dtype=bool)
    for S in pres:
        if len(S) >= 4:
            ii = [idx[t] for t in S]
            O[np.ix_(ii, ii)] = True
    np.fill_diagonal(O, False)
    parent = list(range(n))
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for i, j in zip(*np.nonzero(O)):
        parent[find(i)] = find(j)
    seen = [i for i in range(n) if O[i].any()]
    comps = len({find(i) for i in seen})
    off = ~np.eye(n, dtype=bool)
    return float((~O[off]).mean()), comps, n - len(seen)


def main():
    src = os.path.realpath(sys.argv[1]) + "/gene-trees"
    rows = []
    for ils in ("10M", "500K"):
        for rep in range(1, 11):
            st = species_tree(src, ils, rep)
            for v in VARIANTS:
                for cap in CAPS:
                    rng = random.Random(f"njm-clade-{ils}-{rep}-{v}-{cap}")
                    taxa, pres = presence(st, v, cap, rng)
                    miss, comps, absent = measure(taxa, pres)
                    rows.append({"ils": ils, "rep": rep, "variant": v, "cap": cap, "missing": round(miss, 4),
                                 "components": comps, "taxa_in_no_gene": absent})
    json.dump(rows, open(f"{HERE}/results/full/njm_clade_calib.json", "w"), indent=1)
    print(f"{'variant':8}{'cap':>6}{'missing mean':>14}{'min':>7}{'max':>7}{'connected':>11}{'absent taxa':>13}")
    for v in VARIANTS:
        for cap in CAPS:
            r = [x for x in rows if x["variant"] == v and x["cap"] == cap]
            m = [x["missing"] for x in r]
            print(f"{v:8}{cap:>6}{np.mean(m):>14.3f}{min(m):>7.3f}{max(m):>7.3f}"
                  f"{sum(x['components'] == 1 for x in r):>8}/{len(r)}{np.mean([x['taxa_in_no_gene'] for x in r]):>13.1f}")


if __name__ == "__main__":
    main()
