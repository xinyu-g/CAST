"""set10 (Erysipelotrichaceae, 86 taxa) under its own natural saturation, against the authors' imputation.

set10 is the one bac10 clade with saturated cells in the published Skmer matrix: 57 pairs, 1.56 percent. The
deposit also ships the authors' completed matrices and the trees built from them (dist_skmer_imputed.txt,
skmer_imputed.tre, and the same for NSB), so their imputation can be scored on exactly the cells in question
rather than compared against a reimplementation.

Scored here against the Web of Life reference subtree:
  - the authors' trees: skmer, skmer_imputed, nsb, nsb_jc and their imputed versions, as published
  - our fills on the same raw matrix: NJ*, BioNJ*, MVR*, calpy, Xia stand-in, triangle fill (columbicola_masked.run)
  - M2, the robust four-point completion (m2_fill), with the triangle fill as its fallback

  python bac10_set10_baseline.py <bac10 extracted dir> <work dir>
     ->  results/full/skims_bac10_set10.json, results/full/skims_bac10_set10.md
"""
import json, os, sys
import numpy as np

SKIMS = os.path.dirname(os.path.abspath(__file__))
HERE = os.path.dirname(SKIMS)
ROOT, WORK = sys.argv[1], sys.argv[2]

sys.path.insert(0, SKIMS)
sys.path.insert(0, HERE)
_argv = sys.argv[:]
sys.argv = [_argv[0], "-", "-", "-", WORK]
import columbicola_masked as cm  # noqa: E402
sys.argv = _argv
import bac10, metrics, tree_free as tf  # noqa: E402
from m2_fill import fourpoint_fill  # noqa: E402

RES = f"{HERE}/results/full"
SET10 = "set10/bacfinal-dists-trees"
PUBLISHED = {  # label -> path under set10, relative to the extracted root
    "authors skmer": f"{SET10}/skmer_mash/skmer.tre",
    "authors skmer imputed": f"{SET10}/skmer_mash/skmer_imputed.tre",
    "authors skmer jellyfish": f"{SET10}/skmer_jellyfish/skmer_jf.tre",
    "authors skmer jf imputed": f"{SET10}/skmer_jellyfish/skmer_jf_imputed.tre",
    "authors nsb": f"{SET10}/nsb/nsb.tre",
    "authors nsb imputed": f"{SET10}/nsb/nsb_imputed.tre",
    "authors nsb_jc": f"{SET10}/nsb_jc/nsb_jc.tre",
    "authors nsb_jc imputed": f"{SET10}/nsb_jc/nsb_jc_imputed.tre",
}


def main():
    os.makedirs(WORK, exist_ok=True)
    mat = os.path.join(ROOT, SET10, "skmer_mash", "dist_skmer.txt")
    D, taxa = bac10.read_matrix(mat)
    off = ~np.eye(len(D), dtype=bool)
    missing = int(np.isnan(D[off]).sum() // 2)

    ref_src = os.path.join(ROOT, "set10", "trees", "tree.nwk")
    import dendropy
    t = dendropy.Tree.get(path=ref_src, schema="newick", preserve_underscores=True, rooting="force-rooted")
    t.retain_taxa_with_labels(list(taxa))
    ref = f"{WORK}/reference.tre"
    t.write(path=ref, schema="newick", suppress_rooting=True, suppress_edge_lengths=True)

    out = {"n": len(taxa), "missing_pairs": missing,
           "missing_frac": round(float(np.isnan(D[off]).mean()), 4), "score": {}}

    for label, rel in PUBLISHED.items():
        p = os.path.join(ROOT, rel)
        out["score"][label] = metrics.score(p, ref, taxa) if os.path.exists(p) else "MISSING FILE"

    ours, fb = cm.run(D, taxa, f"{WORK}/ours", ref, None)
    out["score"] |= ours
    out["tri_fallback"] = fb

    tri, _ = tf.triangle_fill(D)
    F, filled, nofit = fourpoint_fill(D, fallback=tri)
    out["m2"] = {"filled": filled, "no_witness": nofit}
    out["score"]["m2_fourpoint"] = metrics.score(tf.fastme(F, taxa, f"{WORK}/m2"), ref, taxa)

    json.dump(out, open(f"{RES}/skims_bac10_set10.json", "w"), indent=1)
    md = ["# set10 (Erysipelotrichaceae, 86 taxa) under natural saturation", "",
          f"{missing} saturated pairs ({out['missing_frac']:.4f} of cells) in the published Skmer matrix. "
          "Scores against the Web of Life reference subtree. The authors' imputed trees come from the deposit.",
          "", "| method | nRF | nQD |", "|---|---|---|"]
    for m, v in out["score"].items():
        md.append(f"| {m} | " + (f"{v['nRF']:.3f} | {v.get('nQD', float('nan')):.3f} |"
                                 if isinstance(v, dict) else f"{v} | - |"))
    md += ["", f"M2 filled {filled} of {missing} pairs from witness quartets; "
               f"{nofit} fell back to the triangle fill.", ""]
    open(f"{RES}/skims_bac10_set10.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
