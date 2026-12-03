"""CAST: Completion-Assisted Species Tree search (two-start version, 2026-11-15).

Stage 1 completes ASTRID's matrix D (mean internode count over the gene trees containing both taxa) in two ways and
runs FastME balanced ME (NNI + SPR) on each completion:
  ASTRID-SP   each missing pair gets the shortest-path length between the two taxa in the graph of observed pairs
              weighted by D, or 2 * max(D) if no path exists;
  ASTRID-Cal  UPGMA* on D gives T0 with internode counts t; fit D ~ a + b * t on the observed pairs by least squares,
              fill each missing pair once with max(0, a + b * t).
Stage 2 runs Asteroid v1.0 (with the -t starting-tree patch) from each stage-1 tree (CAST-SP, CAST-Cal) and returns
the result with the higher Asteroid score. A tie goes to CAST-Cal, as in the pilot (njm_v2_twostart.py).
On a complete matrix both fills equal D, so only one start is run.

Optional study refinement (2026-11-18, study_refine.py): with --studies, a file with one study label per gene line
("backbone" for genes of no study), CAST's tree is refined by GTM with per-study ASTRAL-III trees on the taxa found in
one study only, and the remaining polytomies are resolved with CAST's tree (study_refine.resolve_with).

  python cast.py <gene trees, one Newick per line> <output prefix> [--studies <labels file>]
Writes <prefix>.D.csv, <prefix>.{sp,cal}.{csv,tre} (stage 1), <prefix>.cast_{sp,cal}.* (Asteroid),
<prefix>.cast.tre (the CAST tree) and <prefix>.cast.json (scores and the chosen start). With --studies it also writes
<prefix>.refine/ (constraint trees), <prefix>.gtm.tre, <prefix>.refined.tre and a "refine" entry in <prefix>.cast.json
(whether the refinement was used, or why CAST's tree was kept). Prints the path of the final tree.
"""
import json, os, shutil, subprocess, sys
import dendropy
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import corrected as co, tree_free as tf
import study_refine

HERE = os.path.dirname(os.path.abspath(__file__))
ASTEROID = f"{HERE}/bin/asteroid_v1.0_start"


def sp_fill(D):
    """Shortest-path fill (Floyd-Warshall over the observed pairs); unreachable pairs get 2 * max(D)."""
    W = np.where(np.isnan(D), np.inf, D)
    np.fill_diagonal(W, 0)
    for k in range(len(D)):
        W = np.minimum(W, W[:, k:k + 1] + W[k:k + 1, :])
    F = np.where(np.isinf(W), 2 * np.nanmax(D), W)
    F = np.where(np.isnan(D), F, D)
    np.fill_diagonal(F, 0)
    return F


def cal_fill(D, taxa, prefix):
    """One-round calibrated fill from the UPGMA* tree."""
    up = f"{prefix}.upgma.tre"
    open(up, "w").write(co.upgma_star(D, taxa) + "\n")
    F = np.where(np.isnan(D), co.calibrated_fill(D, co.internode(up, taxa)), D)
    np.fill_diagonal(F, 0)
    return F


def asteroid(genes, start, prefix):
    """Asteroid from a starting tree; returns (best tree path, score), score higher is better."""
    subprocess.run([ASTEROID, "-i", genes, "-p", prefix, "-t", start], check=True, capture_output=True)
    return f"{prefix}.bestTree.newick", float(open(f"{prefix}.scores.txt").read().split()[0])


def main():
    args = sys.argv[1:]
    studies = None
    if "--studies" in args:
        k = args.index("--studies")
        studies = args[k + 1]
        del args[k:k + 2]
    genes, prefix = args[:2]
    taxa = sorted({l.taxon.label for line in open(genes) if line.strip()
                   for l in dendropy.Tree.get(data=line, schema="newick").leaf_node_iter()})
    G, _ = co.gene_matrices(genes, taxa)
    D = co.average(G)
    co.write_csv(f"{prefix}.D.csv", D, taxa)
    np.fill_diagonal(D, 0)
    fills = {"cal": cal_fill(D, taxa, f"{prefix}.cal")}
    if np.isnan(D).any():
        fills["sp"] = sp_fill(D)
    runs = {}
    for s, F in fills.items():
        start = tf.fastme(F, taxa, f"{prefix}.{s}")
        if start is None:
            print(f"stage 1 ({s}) failed: FastME returned no tree", file=sys.stderr)
            continue
        runs[s] = asteroid(genes, start, f"{prefix}.cast_{s}")
    if not runs:
        sys.exit("stage 1 failed for both fills")
    pick = max(sorted(runs), key=lambda s: runs[s][1])  # "cal" sorts first, so a tie goes to CAST-Cal
    shutil.copy(runs[pick][0], f"{prefix}.cast.tre")
    res = {"score": {s: r[1] for s, r in runs.items()}, "pick": pick}
    final = f"{prefix}.cast.tre"
    if studies is not None:
        try:
            final, res["refine"] = study_refine.refine(genes, study_refine.read_labels(studies), final, prefix)
        except Exception as e:  # keep CAST's tree if the refinement breaks
            res["refine"] = {"used": False, "reason": f"error: {e!r}"}
    json.dump(res, open(f"{prefix}.cast.json", "w"), indent=1)
    print(final)


if __name__ == "__main__":
    main()
