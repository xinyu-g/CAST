"""Rerun Nute with the fixed matrix, the counterpart of njm_v2.py.

onekp.matrix counted a degree-2 root as an internal node until 2026-11-08. NJMerge was rerun by njm_v2.py and
ASTRAL-II through build_fix_mirror.py; Nute, 1KP and Upham still carried results from the buggy matrix. The decision of 2026-11-09
was to rerun all three.

Nute reuses njm_v2.run_one unchanged: the run dirs have the same layout (genes.tre, species.tre, m.* trees) and the
same name shape (2M_1_est_c2), so the rep index that seeds the Bhattacharjee & Bayzid fills is still
name.split("_")[1]. Only the directory set and the output file differ.

1KP and Upham need their own paths and are NOT handled here:
  - 1KP run dirs (data/full/onekp/) have no species.tre, because 1KP is real data with no reference tree. Methods
    are compared with each other (self scores), which njm_v2.run_one cannot do.
  - Upham (data/full/upham_<ORDER>/) is not a per-condition run dir at all; it holds per-gene .tre/.fa files and is
    scored by family monophyly plus pairwise nRF. Rerunning it means rerunning upham.py, which already picks up the
    fixed onekp.matrix.

  python v2_rerun.py nute [methods] [workers]   ->  results/full/nute_v2.json, v2.* in each run dir
"""
import json, os, re, sys
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

ARGS = sys.argv[1:]
sys.argv = sys.argv[:1]  # njm_v2 and onekp both parse argv at import
import njm_v2  # noqa: E402

DATASETS = {
    "nute": {
        "base": f"{HERE}/data/full/nute",
        "pattern": r"^(2M|500K)_\d+_(est|true)_(full|c2|u2)$",
        "out": f"{HERE}/results/full/nute_v2.json",
    },
}


def main():
    if not ARGS or ARGS[0] not in DATASETS:
        sys.exit(f"usage: python v2_rerun.py <{'|'.join(DATASETS)}> [methods] [workers]")
    cfg = DATASETS[ARGS[0]]
    methods = ARGS[1].split(",") if len(ARGS) > 1 else njm_v2.METHODS
    workers = int(ARGS[2]) if len(ARGS) > 2 else 4

    dirs = sorted(f"{cfg['base']}/{x}" for x in os.listdir(cfg["base"]) if re.match(cfg["pattern"], x))
    only = os.environ.get("V2_ONLY")
    if only:
        dirs = [x for x in dirs if os.path.basename(x) in only.split(",")]
    missing = [d for d in dirs if not os.path.exists(f"{d}/species.tre")]
    if missing:
        sys.exit(f"no species.tre in {len(missing)} run dirs, e.g. {missing[0]}")
    print(len(dirs), "run dirs,", len(methods), "methods,", workers, "workers", flush=True)

    with Pool(workers) as pool:
        rows = pool.map(njm_v2.run_one, [(x, methods) for x in dirs])
    if not only:
        json.dump(rows, open(cfg["out"], "w"), indent=1)
        print("wrote", cfg["out"], flush=True)


if __name__ == "__main__":
    main()
