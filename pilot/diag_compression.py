"""Diagnostic: is the accuracy ceiling caused by compressed distances in pruned gene trees?

For each dev dataset with missing entries (true gene trees), build a second internode matrix with
the same missing entries and the same genes behind every entry, but with each distance taken from
the complete gene tree instead of the pruned one. Run NJ*, BioNJ*, MVR* on both and compare.
"""
import glob, json, os, random, sys
import numpy as np
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pilot, grid, test_bridge as tb

HERE = os.path.dirname(os.path.abspath(__file__))

def complete_distances(ils, rep, taxa):
    """Internode distances (internal nodes on the path) in each complete true gene tree."""
    cache = f"{HERE}/data/{ils}_{rep}/complete_internode.npy"
    if os.path.exists(cache):
        return np.load(cache)
    idx = {t: i for i, t in enumerate(taxa)}
    out = np.zeros((pilot.NGENES, len(taxa), len(taxa)))
    for g in range(pilot.NGENES):
        t = dendropy.Tree.get(path=f"{HERE}/data/{ils}_{rep}/aln/g{g+1}.tre", schema="newick",
                              rooting="force-unrooted")
        t.collapse_basal_bifurcation()
        for e in t.postorder_edge_iter():
            e.length = 1.0
        pdm = t.phylogenetic_distance_matrix()
        leaves = [x.taxon for x in t.leaf_node_iter()]
        for i, a in enumerate(leaves):
            for b in leaves[i + 1:]:
                d = pdm.distance(a, b) - 1
                out[g, idx[a.label], idx[b.label]] = out[g, idx[b.label], idx[a.label]] = d
    np.save(cache, out)
    return out

def main():
    rows = []
    for path in sorted(glob.glob(f"{HERE}/results/grid/*_true.json")):
        r = json.load(open(path))
        if r["rep"] > 3 or r["cond"] == "uniform40":
            continue
        ils, rep, cond = r["ils"], r["rep"], r["cond"]
        sfile = grid.species_tree_file(ils, rep)
        stree = dendropy.Tree.get(data=pilot.strip_species(open(sfile).read()), schema="newick")
        taxa = sorted(l.taxon.label for l in stree.leaf_node_iter())
        c, b = cond[1:].split("_b")
        pres, _ = grid.presence(stree, taxa, (int(c), float(b) if b != "0" else 0),
                                random.Random(f"{ils}-{rep}-{cond}"))
        G = complete_distances(ils, rep, taxa)
        idx = {t: i for i, t in enumerate(taxa)}
        n = len(taxa)
        S, N = np.zeros((n, n)), np.zeros((n, n))
        for g, keep in pres.items():
            if len(keep) < 4:  # pilot.gene_trees drops these genes too
                continue
            ix = np.array(sorted(idx[t] for t in keep))
            S[np.ix_(ix, ix)] += G[g][np.ix_(ix, ix)]
            N[np.ix_(ix, ix)] += 1
        np.fill_diagonal(N, 0)
        Dc = np.where(N > 0, S / np.maximum(N, 1), np.nan)
        np.fill_diagonal(Dc, 0.0)
        pre = f"{HERE}/data/{ils}_{rep}/{cond}/true"
        m = np.load(f"{pre}.matrix.npz")
        D, Nd = m["D"], m["N"]
        same_mask = bool((np.isnan(D) == np.isnan(Dc)).all() and (N == Nd).all())
        trees = pilot.distance_methods(Dc, N, taxa, f"{pre}.uncompressed")
        row = {"ils": ils, "rep": rep, "cond": cond, "density": r["density"], "same_mask": same_mask,
               "pruned": {m_: r["score"][m_]["nRF"] if r["score"][m_] != "FAIL" else "FAIL"
                          for m_ in ("njs", "bionjs", "mvrs")},
               "uncompressed": {m_: tb.score(sfile, f)["nRF"] if f else "FAIL" for m_, f in trees.items()}}
        rows.append(row); print(json.dumps(row), flush=True)
    json.dump(rows, open(f"{HERE}/results/diag_compression.json", "w"), indent=1)

if __name__ == "__main__":
    main()
