"""SP-tree on the saturation-masked skim matrices (2026-11-30), as an add-on to bac10_saturation.py and
columbicola_saturation.py: the same matrices, masks and seeds, plus the shortest-path fill of CAST (cast.sp_fill)
followed by FastME with SPR (tree_free.fastme), as in stage 1 of CAST.

Each row also stores the missing fraction so it can be checked against the original rows.

  python skims_spfill.py <bac10 extracted dir> <work dir> [reps]  ->  results/full/skims_spfill.json
"""
import json, os, random, sys
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT, WORK = sys.argv[1], sys.argv[2]
REPS = int(sys.argv[3]) if len(sys.argv) > 3 else 5
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
_argv = sys.argv[:]
sys.argv = [_argv[0], "-", "-", "-", WORK]  # columbicola_masked stores argv[1:5] at import
import columbicola_masked as cm  # noqa: E402,F401
sys.argv = _argv
import bac10, metrics, cast, tree_free as tf  # noqa: E402
from bac10_saturation import reference  # noqa: E402

RES = f"{HERE}/results/full"
COL_MAT = f"{HERE}/data/skims/columbicola/skmer-dist-jc.txt"
COL_REF = f"{os.path.dirname(os.path.abspath(__file__))}/columbicola_astral.tre"
FRACS = (0.10, 0.20, 0.30)


def sp_tree(M, taxa, pre, ref):
    t = tf.fastme(cast.sp_fill(M), taxa, pre)
    return "FAIL" if t is None else metrics.score(t, ref, taxa, None)["nRF"]


def masks(D):
    yield D, "base", 0
    for frac in FRACS:
        pct = int(frac * 100)
        M, k = bac10.mask_largest(D, frac)
        yield M, f"sat{pct}", 0
        for rep in range(1, REPS + 1):
            U, _ = bac10.mask_random(D, k, random.Random(rep * 100 + pct))
            yield U, f"uni{pct}", rep


def main():
    os.makedirs(WORK, exist_ok=True)
    jobs = [(name, mat, refp) for name, mat, refp in bac10.sets(ROOT)] + [("columbicola", COL_MAT, COL_REF)]
    rows = []
    for name, mat, refp in jobs:
        D, taxa = bac10.read_matrix(mat)
        d = f"{WORK}/{name}"
        os.makedirs(d, exist_ok=True)
        ref = refp if name == "columbicola" else reference(refp, taxa, f"{d}/reference.tre")
        for M, cond, rep in masks(D):
            off = ~np.eye(len(M), dtype=bool)
            r = {"set": name, "cond": cond, "rep": rep, "missing_frac": round(float(np.isnan(M[off]).mean()), 4),
                 "spfill": sp_tree(M, taxa, f"{d}/{cond}_{rep}.sp", ref)}
            print(json.dumps(r), flush=True)
            rows.append(r)
        json.dump(rows, open(f"{RES}/skims_spfill.json", "w"), indent=1)


if __name__ == "__main__":
    main()
