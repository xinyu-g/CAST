"""Experiment 3: saturation-style masking of real Skmer matrices (bac10, Web of Life clades).

Saturation removes the most distant pairs: a k-mer distance is undefined exactly when two genomes share too few
k-mers, which happens when they are far apart. The study-combination model removes cells by which taxa were
sequenced together, not by distance. This script tests the "missing means far" story directly on real Skmer data,
where the complete matrix is the truth.

Conditions per set, all on the same matrix:
  base            the matrix as published (sets 1-9 complete; set 10 has 57 saturated pairs)
  sat10/20/30     the 10/20/30 percent largest observed distances masked (deterministic, what saturation does)
  uni10/20/30     the same NUMBER of cells masked uniformly at random (5 replicates), the matched control

Methods are those of skims/columbicola_masked.run: NJ*, BioNJ*, MVR* (ape), calpy (calibrated fill-in from
UPGMA*), the Xia stand-in and the JolyTree triangle fill + FastME. Scores are nRF and nQD against each set's Web
of Life reference subtree, pruned to the taxa the matrix has (set5 and set8 trees carry 2 and 1 extra leaves).

  python bac10_saturation.py <bac10 extracted dir> <work dir> [sets] [reps]
     ->  results/full/skims_bac10.json, results/full/skims_bac10.md
"""
import json, os, random, sys
import numpy as np
import dendropy

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT, WORK = sys.argv[1], sys.argv[2]
ONLY = sys.argv[3].split(",") if len(sys.argv) > 3 and sys.argv[3] != "-" else None
REPS = int(sys.argv[4]) if len(sys.argv) > 4 else 5

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
# columbicola_masked reads argv[1:5] at import; it only stores them, so placeholders are safe.
_argv = sys.argv[:]
sys.argv = [_argv[0], "-", "-", "-", WORK]
import columbicola_masked as cm  # noqa: E402
sys.argv = _argv
import bac10  # noqa: E402
from analyze_full import summarize, fmt  # noqa: E402

RES = f"{HERE}/results/full"
FRACS = (0.10, 0.20, 0.30)


def reference(ref_path, taxa, out):
    """The WoL subtree pruned to the matrix taxa (set5 and set8 trees have extra leaves)."""
    t = dendropy.Tree.get(path=ref_path, schema="newick", preserve_underscores=True, rooting="force-rooted")
    have = {l.taxon.label for l in t.leaf_node_iter()}
    if not set(taxa) <= have:
        raise ValueError(f"{ref_path}: matrix taxa missing from the tree: {sorted(set(taxa) - have)[:5]}")
    t.retain_taxa_with_labels(list(taxa))
    t.write(path=out, schema="newick", suppress_rooting=True, suppress_edge_lengths=True)
    return out


mask_largest, mask_random, connected = bac10.mask_largest, bac10.mask_random, bac10.connected


def row(D, taxa, pre, ref, tag, rep, extra=None):
    off = ~np.eye(len(D), dtype=bool)
    r = {"set": tag[0], "cond": tag[1], "rep": rep, "n": len(taxa),
         "missing_frac": round(float(np.isnan(D[off]).mean()), 4),
         "connected": connected(D)} | (extra or {})
    r["score"], r["tri_fallback"] = cm.run(D, taxa, pre, ref, None)
    print(json.dumps({k: r[k] for k in ("set", "cond", "rep", "missing_frac")} |
                     {"nRF": {m: v if v == "FAIL" else v["nRF"] for m, v in r["score"].items()}}), flush=True)
    return r


def main():
    os.makedirs(WORK, exist_ok=True)
    rows = []
    for name, mat, ref_path in bac10.sets(ROOT):
        if ONLY and name not in ONLY:
            continue
        D, taxa = bac10.read_matrix(mat)
        d = f"{WORK}/{name}"
        os.makedirs(d, exist_ok=True)
        ref = reference(ref_path, taxa, f"{d}/reference.tre")
        rows.append(row(D, taxa, f"{d}/base", ref, (name, "base"), 0))
        for frac in FRACS:
            M, k = mask_largest(D, frac)
            pct = int(frac * 100)
            rows.append(row(M, taxa, f"{d}/sat{pct}", ref, (name, f"sat{pct}"), 0, {"masked_pairs": k}))
            for rep in range(1, REPS + 1):
                U, ku = mask_random(D, k, random.Random(rep * 100 + pct))
                rows.append(row(U, taxa, f"{d}/uni{pct}_{rep}", ref, (name, f"uni{pct}"), rep, {"masked_pairs": ku}))
        json.dump(rows, open(f"{RES}/skims_bac10.json", "w"), indent=1)
    summarise(rows)


def err(r, m, metric="nRF"):
    v = r["score"].get(m)
    return None if v in (None, "FAIL") else v[metric]


def summarise(rows):
    md = ["# Experiment 3: saturation masking of real Skmer matrices (bac10 Web of Life clades)", "",
          "Nine clades of 32-46 taxa with complete Skmer matrices, plus set10 (Erysipelotrichaceae, 86 taxa, "
          "57 saturated pairs). sat10/20/30 mask the largest observed distances, which is what saturation does; "
          "uni10/20/30 mask the same number of cells at random. Scores against the Web of Life reference subtree.", ""]
    conds = ["base"] + [f"{p}{i}" for i in (10, 20, 30) for p in ("sat", "uni")]
    for metric in ("nRF", "nQD"):
        md += [f"## Mean {metric} (F = failures)", "",
               "| cond | missing | " + " | ".join(cm.METHODS) + " |", "|" + "---|" * (len(cm.METHODS) + 2)]
        for cond in conds:
            R = [r for r in rows if r["cond"] == cond]
            if not R:
                continue
            cells = []
            for m in cm.METHODS:
                v = [err(r, m, metric) for r in R]
                ok = [x for x in v if x is not None]
                cells.append(("-" if not ok else f"{np.mean(ok):.3f}") + (f" ({len(v) - len(ok)}F)" if len(v) > len(ok) else ""))
            md.append(f"| {cond} | {np.mean([r['missing_frac'] for r in R]):.3f} | " + " | ".join(cells) + " |")
        md.append("")
    # saturation versus a random mask of the same size, paired within set and percentage
    md += ["## Saturation mask minus uniform mask of the same size (paired by set, nRF)", "",
           "Positive = masking the largest distances hurts more than masking at random.", "",
           "| method | 10% | 20% | 30% | all |", "|---|---|---|---|---|"]
    for m in cm.METHODS:
        cells = []
        for pct in (10, 20, 30, None):
            d = []
            for s in sorted({r["set"] for r in rows}):
                for p in ([pct] if pct else (10, 20, 30)):
                    sat = next((r for r in rows if r["set"] == s and r["cond"] == f"sat{p}"), None)
                    uni = [r for r in rows if r["set"] == s and r["cond"] == f"uni{p}"]
                    if sat and uni and err(sat, m) is not None:
                        u = [err(r, m) for r in uni if err(r, m) is not None]
                        d.append(err(sat, m) - float(np.mean(u)) if u else None)
            cells.append(summarize(d))
        md.append(f"| {m} | " + " | ".join(fmt(c) for c in cells) + " |")
    md.append("")
    md += ["## Fills versus NJ* under saturation masking (sat conditions, nRF)", "",
           "| pair | 10% | 20% | 30% |", "|---|---|---|---|"]
    for a in ("calpy", "xia", "tri_fme", "bionjs"):
        cells = []
        for pct in (10, 20, 30):
            R = [r for r in rows if r["cond"] == f"sat{pct}"]
            cells.append(summarize([None if err(r, a) is None or err(r, "njs") is None else err(r, a) - err(r, "njs")
                                    for r in R]))
        md.append(f"| {a} − njs | " + " | ".join(fmt(c) for c in cells) + " |")
    md.append("")
    open(f"{RES}/skims_bac10.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
