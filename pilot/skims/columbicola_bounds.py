"""Step 1 (2026-11-08): bound-constrained refill (M1) on the Columbicola skim masks.

M1 fills each missing cell with the current tree's estimate clipped into [L, U] from the observed entries
(tree_free.bnd). Variants as in tree_free.py: bnd_bl, bnd_cal, bnd_bl_it, bnd_bl_soft, bnd_bl_bionj. The parents
are rerun on the same masks for the paired comparison: tri_fme (triangle fill + FastME) and bl_upgma (the
branch-length fill of columbicola_variants.py), plus NJ* and BioNJ*. Masks, seeds and reference are those of
columbicola_masked.py, whose functions are reused; earlier results are not touched. No pair is saturated on
Columbicola, so the L >= tau option is not used here (step 3).

  python columbicola_bounds.py <skmer matrix> <reference nexus> <map tsv> <work dir> [reps]   (same args as columbicola_masked.py)
"""
import json, os, random, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import columbicola_masked as cm   # reads the same argv
from columbicola_masked import pilot, metrics, co, tf, summarize, fmt
from columbicola_variants import refill, ls_path_lengths

METHODS = ["njs", "bionjs", "tri_fme", "bl_upgma", "bnd_bl", "bnd_cal", "bnd_bl_it", "bnd_bl_soft", "bnd_bl_bionj"]
PAIRS = [("bnd_bl", "tri_fme"), ("bnd_bl", "bl_upgma"), ("bnd_cal", "tri_fme"), ("bnd_cal", "bl_upgma"),
         ("bnd_bl_it", "bl_upgma"), ("bnd_bl_soft", "bl_upgma"), ("bnd_bl_bionj", "bl_upgma"),
         ("bl_upgma", "tri_fme"), ("bnd_bl", "njs")]


def run(D, taxa, pre, ref, groups):
    N = np.where(np.isnan(D), 0.0, 1.0)
    trees = {k: v for k, v in pilot.distance_methods(D, N, taxa, pre).items() if k in ("njs", "bionjs")}
    F, _ = tf.triangle_fill(D)
    trees["tri_fme"] = tf.fastme(F, taxa, f"{pre}.tri")
    upgma = f"{pre}.upgma.tre"
    open(upgma, "w").write(co.upgma_star(D, taxa) + "\n")
    trees["bl_upgma"] = refill(D, taxa, f"{pre}.blu", upgma, lambda D_, t: ls_path_lengths(D_, t, taxa))
    info = {}
    for m in METHODS[4:]:
        kw = dict(tf.BND[m])
        if m == "bnd_bl_bionj":
            if metrics.ok(trees.get("bionjs")):
                kw["start"] = trees["bionjs"]
            else:
                info[m + "_start"] = "upgma_fallback"
        trees[m], info[m] = tf.bnd(D, taxa, f"{pre}.{tf.BND_PREFIX[m]}", **kw)
    return {m: metrics.score(t, ref, taxa, groups) for m, t in trees.items()}, info


def main():
    os.makedirs(cm.WORK, exist_ok=True)
    D, taxa = cm.read_matrix(cm.MAT)
    D[D >= 5.0] = np.nan
    np.fill_diagonal(D, 0)
    stree, ref = cm.reference(taxa)
    full, _ = run(D, taxa, f"{cm.WORK}/full", ref, None)
    rows = [{"cond": "full", "rep": 0, "score": full}]
    for c in cm.CONDS:
        for rep in range(1, cm.REPS + 1):
            O, sets = cm.observed(stree, taxa, c, random.Random(rep * 1000 + c))
            Dm = np.where(O, D, np.nan)
            np.fill_diagonal(Dm, 0)
            score, info = run(Dm, taxa, f"{cm.WORK}/c{c}_{rep}", ref, sets)
            r = {"cond": f"c{c}", "rep": rep, "score": score, "info": info}
            print(json.dumps({"cond": r["cond"], "rep": rep,
                              "nRF": {m: v if v == "FAIL" else v["nRF"] for m, v in score.items()}}), flush=True)
            rows.append(r)
    json.dump(rows, open(f"{cm.RES}/skims_columbicola_bounds.json", "w"), indent=1)
    md = ["# Step 1: bound-constrained refill (M1) on Columbicola skims", "",
          "Same masks, seeds and reference as skims_columbicola.md. Script `pilot/skims/columbicola_bounds.py`.", ""]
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
        for a, b in PAIRS:
            d = []
            for r in masked:
                x, y = r["score"].get(a), r["score"].get(b)
                d.append(None if x in (None, "FAIL") or y in (None, "FAIL") else x[metric] - y[metric])
            md.append(f"| {a} − {b} | {fmt(summarize(d))} |")
        md.append("")
    open(f"{cm.RES}/skims_columbicola_bounds.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
