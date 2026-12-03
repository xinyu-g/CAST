"""Mirror of the NJMerge (estimated gene trees) and ASTRAL-II run dirs with the fixed matrix.

data/full_fix/<ds>/<run>/ links genes.tre, species.tre, row.json and m.astrid2p.tre (gene-tree inputs and
outputs that the matrix bug did not touch) and rebuilds everything derived from the matrix that the research
scripts read: m.D.csv, m.N.csv, NJ*/BioNJ*/MVR* (m.*.tre), calpy (m.calpy.*) and calibrated fill-in from the
fixed ASTRID-2 tree (m.calfill.*). The research scripts then run unchanged with FULL_DIR=full_fix.

  python build_fix_mirror.py [workers]
"""
import os, re, sys
from multiprocessing import Pool
sys.argv, ARGS = sys.argv[:1] + ["/nonexistent", "1"], sys.argv[1:]  # onekp parses argv at import
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import onekp, pilot, corrected as co, tree_free as tf

HERE = os.path.dirname(os.path.abspath(__file__))
PATS = {"njm": r"^(10M|500K)_\d+_est_(c2|c4|c8|u2|full)$", "astral2": r"^(high|low)_\d+_est_(c2|c4|c8|u2|full)$"}
LINKS = ("genes.tre", "species.tre", "row.json", "m.astrid2p.tre")


def build(job):
    ds, name = job
    src, dst = f"{HERE}/data/full/{ds}/{name}", f"{HERE}/data/full_fix/{ds}/{name}"
    os.makedirs(dst, exist_ok=True)
    for f in LINKS:
        if os.path.exists(f"{src}/{f}") and not os.path.lexists(f"{dst}/{f}"):
            os.symlink(f"{src}/{f}", f"{dst}/{f}")
    if os.path.exists(f"{dst}/m.calpy.spr.tre") and os.path.exists(f"{dst}/m.calfill.fillfme.tre"):
        return name
    taxa = tf.read_taxa(src)
    D, N = onekp.matrix(f"{dst}/genes.tre", taxa)
    pilot.distance_methods(D, N, taxa, f"{dst}/m")          # writes m.D.csv, m.N.csv, m.{njs,bionjs,mvrs}.tre
    co.astrid_py(D, taxa, f"{dst}/m.calpy")
    if os.path.exists(f"{dst}/m.astrid2p.tre"):
        co.build_trees(D, co.internode(f"{dst}/m.astrid2p.tre", taxa), taxa, f"{dst}/m.calfill")
    print(ds, name, flush=True)
    return name


def main():
    jobs = [(ds, x) for ds, pat in PATS.items() for x in sorted(os.listdir(f"{HERE}/data/full/{ds}")) if re.match(pat, x)]
    print(len(jobs), "run dirs", flush=True)
    with Pool(int(ARGS[0]) if ARGS else 4) as pool:
        pool.map(build, jobs)


if __name__ == "__main__":
    main()
