"""Gate 1 follow-up: two last fixes for calibrated fill-in on Columbicola skims, before dropping skims.

calpy fills missing cells with a + b * (internode count of the current tree). Skim distances are additive path
lengths with uneven branch lengths, so the fill may be the wrong model. Variants:

  bl_upgma     calpy's schedule (UPGMA*, fill + FastME NNI, fill + FastME NNI + SPR), but each fill is the current
               tree's path length: branch lengths are fit by least squares on the observed cells only (negative
               lengths clipped to 0), and every missing cell gets the summed lengths on its path.
  calpy_bionj  calpy unchanged, but started from the BioNJ* tree instead of UPGMA*.
  bl_bionj     both changes.
NJ* is rerun on the same masks for the paired comparison. Masks, seeds and reference are those of
columbicola_masked.py, whose functions are reused; its own results are not touched.

  python columbicola_variants.py <skmer matrix> <reference nexus> <map tsv> <work dir> [reps]   (same args as columbicola_masked.py)
"""
import json, os, random, subprocess, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import columbicola_masked as cm   # reads the same argv
from columbicola_masked import pilot, metrics, co, summarize, fmt

METHODS = ["njs", "bionjs", "calpy", "calpy_bionj", "bl_upgma", "bl_bionj"]


def ls_path_lengths(D, tree_file, taxa):
    """Path lengths of the tree with branch lengths fit by least squares on the observed off-diagonal cells."""
    n = len(taxa)
    splits = list(metrics.read_splits(tree_file, taxa))
    S = np.zeros((len(splits), n))
    for k, s in enumerate(splits):
        S[k, list(s)] = 1
    iu, ju = np.triu_indices(n, 1)
    # Pair (u, v) uses split k when exactly one of u, v is on its side, plus the two leaf edges.
    A = np.hstack([np.abs(S[:, iu] - S[:, ju]).T, np.zeros((len(iu), n))])
    A[np.arange(len(iu)), len(splits) + iu] = 1
    A[np.arange(len(iu)), len(splits) + ju] = 1
    obs = ~np.isnan(D[iu, ju])
    w = np.clip(np.linalg.lstsq(A[obs], D[iu, ju][obs], rcond=None)[0], 0, None)
    P = np.zeros((n, n))
    P[iu, ju] = P[ju, iu] = A @ w
    return P


def refill(D, taxa, prefix, start_tree, fill):
    rs = f"{cm.HERE}/fastme_fill.R"
    if not os.path.exists(rs):
        open(rs, "w").write(co.FASTME_R)
    tree = start_tree
    for step in ("nni", "spr"):
        F = np.where(np.isnan(D), fill(D, tree), D)
        np.fill_diagonal(F, 0)
        co.write_csv(f"{prefix}.{step}.csv", F, taxa)
        out = f"{prefix}.{step}.tre"
        subprocess.run(["Rscript", rs, f"{prefix}.{step}.csv", out, step], capture_output=True)
        if not metrics.ok(out):
            return None
        tree = out
    return tree


def run(D, taxa, pre, ref, groups):
    N = np.where(np.isnan(D), 0.0, 1.0)
    trees = {k: v for k, v in pilot.distance_methods(D, N, taxa, pre).items() if k in ("njs", "bionjs")}
    upgma = f"{pre}.upgma.tre"
    open(upgma, "w").write(co.upgma_star(D, taxa) + "\n")
    cal = lambda D_, t: co.calibrated_fill(D_, co.internode(t, taxa))
    bl = lambda D_, t: ls_path_lengths(D_, t, taxa)
    trees["calpy"] = refill(D, taxa, f"{pre}.calpy", upgma, cal)
    trees["bl_upgma"] = refill(D, taxa, f"{pre}.blu", upgma, bl)
    if metrics.ok(trees.get("bionjs")):
        trees["calpy_bionj"] = refill(D, taxa, f"{pre}.calb", trees["bionjs"], cal)
        trees["bl_bionj"] = refill(D, taxa, f"{pre}.blb", trees["bionjs"], bl)
    else:
        trees["calpy_bionj"] = trees["bl_bionj"] = None
    return {m: metrics.score(t, ref, taxa, groups) for m, t in trees.items()}


def main():
    os.makedirs(cm.WORK, exist_ok=True)
    D, taxa = cm.read_matrix(cm.MAT)
    D[D >= 5.0] = np.nan
    np.fill_diagonal(D, 0)
    stree, ref = cm.reference(taxa)
    full = run(D, taxa, f"{cm.WORK}/full", ref, None)
    print(json.dumps({"cond": "full", "nRF": {m: v if v == "FAIL" else v["nRF"] for m, v in full.items()}}), flush=True)
    rows = [{"cond": "full", "rep": 0, "score": full}]
    for c in cm.CONDS:
        for rep in range(1, cm.REPS + 1):
            O, sets = cm.observed(stree, taxa, c, random.Random(rep * 1000 + c))
            Dm = np.where(O, D, np.nan)
            np.fill_diagonal(Dm, 0)
            r = {"cond": f"c{c}", "rep": rep, "score": run(Dm, taxa, f"{cm.WORK}/c{c}_{rep}", ref, sets)}
            print(json.dumps({"cond": r["cond"], "rep": rep,
                              "nRF": {m: v if v == "FAIL" else v["nRF"] for m, v in r["score"].items()}}), flush=True)
            rows.append(r)
    json.dump(rows, open(f"{cm.RES}/skims_columbicola_variants.json", "w"), indent=1)
    md = ["# Gate 1 follow-up: calibrated fill-in variants on Columbicola skims", "",
          "Same masks, seeds and reference as skims_columbicola.md. bl = fill from least-squares branch-length path "
          "distances; _bionj = start from the BioNJ* tree instead of UPGMA*.", ""]
    for metric in ("nRF", "nQD"):
        md += [f"## Mean {metric}", "", "| cond | " + " | ".join(METHODS) + " |", "|" + "---|" * (len(METHODS) + 1)]
        for cond in ["full"] + [f"c{c}" for c in cm.CONDS]:
            R = [r for r in rows if r["cond"] == cond]
            cells = []
            for m in METHODS:
                v = [r["score"].get(m) for r in R]
                ok = [x[metric] for x in v if x not in (None, "FAIL")]
                cells.append(("-" if not ok else f"{np.mean(ok):.3f}") + (f" ({len(v) - len(ok)}F)" if len(v) > len(ok) else ""))
            md.append(f"| {cond} | " + " | ".join(cells) + " |")
        md += ["", f"## Paired differences ({metric}, first − second, masked runs)", "", "| pair | diff [95% CI] |", "|---|---|"]
        masked = [r for r in rows if r["cond"] != "full"]
        for a, b in (("bl_upgma", "njs"), ("calpy_bionj", "njs"), ("bl_bionj", "njs"), ("bl_bionj", "bionjs"),
                     ("bl_upgma", "calpy"), ("calpy_bionj", "calpy")):
            d = []
            for r in masked:
                x, y = r["score"].get(a), r["score"].get(b)
                d.append(None if x in (None, "FAIL") or y in (None, "FAIL") else x[metric] - y[metric])
            md.append(f"| {a} − {b} | {fmt(summarize(d))} |")
        md.append("")
    open(f"{cm.RES}/skims_columbicola_variants.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
