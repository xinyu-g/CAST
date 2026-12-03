"""Experiment 3, second dataset: saturation-style masking of the Columbicola skim matrix.

columbicola_masked.py masks by study structure (which taxa were sequenced together). Saturation masks by
distance: a k-mer distance is undefined exactly when two genomes are far apart. This script runs the bac10
conditions on Columbicola, so the two real skim datasets are directly comparable.

  base            the complete Skmer JC matrix (61 taxa, no saturated pairs)
  sat10/20/30     the 10/20/30 percent largest distances masked
  uni10/20/30     the same number of cells masked at random (5 replicates), the matched control

Methods and scoring are those of columbicola_masked.run, against the same ASTRAL reference of 977 genes
(skims/columbicola_astral.tre, already mapped to the SRR labels the matrix uses).

  python columbicola_saturation.py <work dir> [reps]
     ->  results/full/skims_columbicola_sat.json, results/full/skims_columbicola_sat.md
"""
import json, os, random, sys
import numpy as np

SKIMS = os.path.dirname(os.path.abspath(__file__))
HERE = os.path.dirname(SKIMS)
WORK = sys.argv[1]
REPS = int(sys.argv[2]) if len(sys.argv) > 2 else 5

sys.path.insert(0, SKIMS)
sys.path.insert(0, HERE)
_argv = sys.argv[:]
sys.argv = [_argv[0], "-", "-", "-", WORK]   # columbicola_masked stores argv[1:5] at import
import columbicola_masked as cm  # noqa: E402
sys.argv = _argv
import bac10  # noqa: E402
from analyze_full import summarize, fmt  # noqa: E402

RES = f"{HERE}/results/full"
MAT = f"{HERE}/data/skims/columbicola/skmer-dist-jc.txt"
REF = f"{SKIMS}/columbicola_astral.tre"
FRACS = (0.10, 0.20, 0.30)


mask_largest, mask_random = bac10.mask_largest, bac10.mask_random


def err(r, m, metric="nRF"):
    v = r["score"].get(m)
    return None if v in (None, "FAIL") else v[metric]


def main():
    os.makedirs(WORK, exist_ok=True)
    D, taxa = bac10.read_matrix(MAT)
    rows = []

    def go(M, cond, rep, extra=None):
        off = ~np.eye(len(M), dtype=bool)
        r = {"set": "columbicola", "cond": cond, "rep": rep, "n": len(taxa),
             "missing_frac": round(float(np.isnan(M[off]).mean()), 4)} | (extra or {})
        r["score"], r["tri_fallback"] = cm.run(M, taxa, f"{WORK}/{cond}_{rep}", REF, None)
        print(json.dumps({k: r[k] for k in ("cond", "rep", "missing_frac")} |
                         {"nRF": {m: v if v == "FAIL" else v["nRF"] for m, v in r["score"].items()}}), flush=True)
        rows.append(r)

    go(D, "base", 0)
    for frac in FRACS:
        pct = int(frac * 100)
        M, k = mask_largest(D, frac)
        go(M, f"sat{pct}", 0, {"masked_pairs": k})
        for rep in range(1, REPS + 1):
            U, ku = mask_random(D, k, random.Random(rep * 100 + pct))
            go(U, f"uni{pct}", rep, {"masked_pairs": ku})
        json.dump(rows, open(f"{RES}/skims_columbicola_sat.json", "w"), indent=1)

    md = ["# Experiment 3: saturation masking of the Columbicola skim matrix (61 taxa)", "",
          "sat10/20/30 mask the largest observed distances, which is what saturation does; uni10/20/30 mask the "
          "same number of cells at random. Scores against the ASTRAL tree of 977 genes.", ""]
    for metric in ("nRF", "nQD"):
        md += [f"## Mean {metric}", "", "| cond | missing | " + " | ".join(cm.METHODS) + " |",
               "|" + "---|" * (len(cm.METHODS) + 2)]
        for cond in ["base"] + [f"{p}{i}" for i in (10, 20, 30) for p in ("sat", "uni")]:
            R = [r for r in rows if r["cond"] == cond]
            if not R:
                continue
            cells = []
            for m in cm.METHODS:
                ok = [x for x in (err(r, m, metric) for r in R) if x is not None]
                cells.append("-" if not ok else f"{np.mean(ok):.3f}")
            md.append(f"| {cond} | {np.mean([r['missing_frac'] for r in R]):.3f} | " + " | ".join(cells) + " |")
        md.append("")
    md += ["## Saturation mask minus uniform mask of the same size (nRF)", "",
           "Positive = masking the largest distances hurts more than masking at random.", "",
           "| method | 10% | 20% | 30% |", "|---|---|---|---|"]
    for m in cm.METHODS:
        cells = []
        for pct in (10, 20, 30):
            sat = next((r for r in rows if r["cond"] == f"sat{pct}"), None)
            uni = [err(r, m) for r in rows if r["cond"] == f"uni{pct}" and err(r, m) is not None]
            cells.append(f"{err(sat, m) - float(np.mean(uni)):+.3f}" if sat and err(sat, m) is not None and uni else "-")
        md.append(f"| {m} | " + " | ".join(cells) + " |")
    md.append("")
    open(f"{RES}/skims_columbicola_sat.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
