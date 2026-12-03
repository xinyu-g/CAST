"""Cheap tests after M1 on the Columbicola skim masks: fixed-position fills
alpha * U + (1 - alpha) * L with 2 * max or bl on the no-witness cells (tree_free.pos_fill). The parents tri_fme
and bl_upgma are rerun on the same masks for pairing. Masks, seeds and reference are those of
columbicola_masked.py; earlier results are not touched.

  python columbicola_position.py <skmer matrix> <reference nexus> <map tsv> <work dir> [reps]   (same args as columbicola_masked.py)
"""
import json, os, random, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import columbicola_masked as cm   # reads the same argv
from columbicola_masked import metrics, co, tf, summarize, fmt
from columbicola_variants import refill, ls_path_lengths

POS = ["pos50_max", "pos75_max", "pos50_bl", "pos75_bl", "pos100_bl"]
METHODS = ["tri_fme", "bl_upgma"] + POS


def run(D, taxa, pre, ref, groups):
    F, _ = tf.triangle_fill(D)
    trees = {"tri_fme": tf.fastme(F, taxa, f"{pre}.tri")}
    upgma = f"{pre}.upgma.tre"
    open(upgma, "w").write(co.upgma_star(D, taxa) + "\n")
    trees["bl_upgma"] = refill(D, taxa, f"{pre}.blu", upgma, lambda D_, t: ls_path_lengths(D_, t, taxa))
    for m in POS:
        trees[m] = tf.pos_fill(D, taxa, f"{pre}.{m}", *tf.POS[m])[0]
    return {m: metrics.score(t, ref, taxa, groups) for m, t in trees.items()}


def main():
    os.makedirs(cm.WORK, exist_ok=True)
    D, taxa = cm.read_matrix(cm.MAT)
    D[D >= 5.0] = np.nan
    np.fill_diagonal(D, 0)
    stree, ref = cm.reference(taxa)
    rows = []
    for c in cm.CONDS:
        for rep in range(1, cm.REPS + 1):
            O, sets = cm.observed(stree, taxa, c, random.Random(rep * 1000 + c))
            Dm = np.where(O, D, np.nan)
            np.fill_diagonal(Dm, 0)
            rows.append({"cond": f"c{c}", "rep": rep, "score": run(Dm, taxa, f"{cm.WORK}/c{c}_{rep}", ref, sets)})
            print(json.dumps({"cond": f"c{c}", "rep": rep,
                              "nRF": {m: v if v == "FAIL" else v["nRF"] for m, v in rows[-1]["score"].items()}}), flush=True)
    json.dump(rows, open(f"{cm.RES}/skims_columbicola_position.json", "w"), indent=1)


if __name__ == "__main__":
    main()
