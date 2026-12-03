"""Calibration for fragmentary taxa and clade-based deletion on the 1000-taxon NJMerge data (2026-11-28). No methods.

Goal: the same undefined fractions as on the 101-taxon data with 200 genes, now with 1000 genes and 1001 taxa.
  fragmentary  f in {0.25, 0.5, 0.75}; target 5%, 21%, 50% undefined; choose M (genes per fragmentary taxon)
  clade        B, OB at three levels and O at the lowest; target about 37%, 68%, 77% undefined; choose the cap on clade
               size (fraction of taxa). Backbone: 20% of the genes, 20 taxa from each of the 8 groups of c = 8 (scaled
               from 2 at 101 taxa, as for random studies). Outgroups: 2 taxa from the sister clade (unchanged).
Undefined fraction is over pairs of taxa present in at least one gene with >= 4 taxa; 'conn' is the fraction of draws
whose graph of observed pairs is connected.

  python calib1000.py <dir with 1000tax-*gen-{10M,500K}/> [reps]   ->  results/full/calib1000.json
"""
import json, os, random, sys
import numpy as np
SRC = os.path.realpath(sys.argv[1])
REPS = [int(x) for x in (sys.argv[2] if len(sys.argv) > 2 else "1").split(",")]
sys.argv = [sys.argv[0], SRC, "1", "full", "1"]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import njm1000_pilot as P
import grid
from scipy.sparse.csgraph import connected_components

NG, DROPOUT, MIN_CLADE, BB_FRAC, BB_PER_GROUP = 1000, 0.1, 5, 0.2, 20


def undefined(taxa, pres):
    idx = {t: i for i, t in enumerate(taxa)}
    rows = [S for S in pres if len(S) >= 4]
    X = np.zeros((len(rows), len(taxa)), dtype=np.float32)
    for r, S in enumerate(rows):
        X[r, [idx[t] for t in S]] = 1
    present = X.sum(axis=0) > 0
    C = (X.T @ X)[np.ix_(present, present)] > 0
    m = C.shape[0]
    miss = 1 - (C.sum() - m) / (m * (m - 1))
    ncomp = connected_components(C, directed=False)[0]
    return float(miss), ncomp == 1


def frag(taxa, gene_taxa, f, M, rng):
    fr = set(rng.sample(taxa, round(f * len(taxa))))
    pres = [{t for t in sorted(gt) if t not in fr and rng.random() >= DROPOUT} for gt in gene_taxa]
    for t in sorted(fr):
        for g in rng.sample(range(len(gene_taxa)), M):
            if t in gene_taxa[g]:
                pres[g].add(t)
    return pres


def clade(st, gene_taxa, variant, cap, rng):
    taxa = sorted(l.taxon.label for l in st.leaf_node_iter())
    n = len(taxa)
    clades = [nd for nd in st.preorder_node_iter() if MIN_CLADE <= len(nd.leaf_nodes()) <= round(cap * n)]
    backbone = set()
    for S in grid.cut_groups(st, 8):
        backbone |= set(rng.sample(sorted(S), min(BB_PER_GROUP, len(S))))
    nb = round(BB_FRAC * NG) if "B" in variant else 0
    pres = []
    for g in range(NG):
        if g < nb:
            study = set(backbone)
        else:
            nd = rng.choice(clades)
            study = {l.taxon.label for l in nd.leaf_nodes()}
            if "O" in variant:
                sis = sorted(l.taxon.label for s in nd.sister_nodes() for l in s.leaf_nodes())
                study |= set(rng.sample(sis, min(2, len(sis))))
        pres.append({t for t in sorted(study) if rng.random() >= DROPOUT} & gene_taxa[g])
    return pres


def main():
    out = {"frag": [], "clade": []}
    for ils in ("10M", "500K"):
        for rep in REPS:
            st, gts, taxa = P.load(ils, rep)
            gene_taxa = [{l.taxon.label for l in t.leaf_node_iter()} for t in gts]
            if os.environ.get("CLADE_FINE"):  # finer clade grid, several draws per cap (2026-11-28, second pass)
                caps = [round(0.30 + 0.02 * i, 2) for i in range(6)] + [round(0.50 + 0.02 * i, 2) for i in range(9)] + \
                       [round(0.80 + 0.02 * i, 2) for i in range(9)]
                for variant in ("B", "OB", "O"):
                    for cap in caps:
                        for k in range(3):
                            miss, conn = undefined(taxa, clade(st, gene_taxa, variant, cap,
                                                              random.Random(f"calf-{ils}-{rep}-{variant}-{cap}-{k}")))
                            out["clade"].append({"ils": ils, "rep": rep, "variant": variant, "cap": cap, "draw": k,
                                                 "miss": miss, "conn": conn})
                print(ils, rep, "done", flush=True)
                continue
            for M in (5, 8, 10, 11, 12, 14, 16, 20, 25):
                for f in (0.25, 0.5, 0.75):
                    miss, conn = undefined(taxa, frag(taxa, gene_taxa, f, M, random.Random(f"cal-{ils}-{rep}-{M}-{f}")))
                    out["frag"].append({"ils": ils, "rep": rep, "M": M, "f": f, "miss": miss, "conn": conn})
            for variant in ("B", "OB", "O"):
                for cap in (0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.45, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95):
                    miss, conn = undefined(taxa, clade(st, gene_taxa, variant, cap,
                                                      random.Random(f"cal-{ils}-{rep}-{variant}-{cap}")))
                    out["clade"].append({"ils": ils, "rep": rep, "variant": variant, "cap": cap, "miss": miss,
                                         "conn": conn})
            print(ils, rep, "done", flush=True)
    os.makedirs(f"{P.HERE}/results/full", exist_ok=True)
    name = "calib1000_fine" if os.environ.get("CLADE_FINE") else "calib1000"
    json.dump(out, open(f"{P.HERE}/results/full/{name}.json", "w"), indent=1)
    import collections
    fm = collections.defaultdict(list)
    for r in out["frag"]:
        fm[(r["M"], r["f"])].append(r["miss"])
    print("frag  M  f  miss")
    for (M, f), v in sorted(fm.items()):
        print(f"frag {M:3d} {f:.2f} {np.mean(v):.3f}")
    cm = collections.defaultdict(list)
    for r in out["clade"]:
        cm[(r["variant"], r["cap"])].append((r["miss"], r["conn"]))
    for (v, c), x in sorted(cm.items()):
        print(f"clade {v:2s} {c:.2f} miss {np.mean([a for a, _ in x]):.3f} conn {np.mean([b for _, b in x]):.2f}")


if __name__ == "__main__":
    main()
