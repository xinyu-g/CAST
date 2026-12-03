"""Remaining methods on the clade-based deletion datasets of njm_clade.py (2026-11-10), as in the proposal's planned work.

Runs in each data/full/njm_clade/<run> dir on the matrix and gene trees that njm_clade.py wrote (m.D.csv, genes.tre)
and scores against its pruned species.tre. New files use the prefix "x."; row.json and the m.* files are not touched.

  bionjs, mvrs        ape BioNJ*, MVR*; njm_clade.py already wrote m.bionjs.tre and m.mvrs.tre, which are rescored
  astrid2p, astrid2   modified (patched) and released ASTRID-2, in Docker (grid.run_astrid2)
  tri                 triangle fill (JolyTree rule) + FastME NNI + SPR
  asteroid_r0         Asteroid v1.0 with -r 0: one search from Asteroid's own ASTRID tree
  astral4             ASTRAL-IV (ASTER v1.23.4.6, defaults, one thread)
  mf, ae              Bhattacharjee & Bayzid 2020 matrix factorization / autoencoder + FastME NNI + SPR (env bb2020)
Methods run in this order, and each run dir saves x.json after every method, so a rerun resumes where it stopped.

  python njm_clade_extra.py [methods] [workers]   ->  results/full/njm_clade_extra.json

EXTRA_SET=njm_rand or EXTRA_SET=njm_frag (2026-11-15) runs the same methods on the random-studies and
fragmentary-taxa datasets in data/full/<set>  ->  results/full/<set>_extra.json.
"""
import json, os, subprocess, sys, time
from multiprocessing import Pool
import numpy as np
sys.argv, ARGS = sys.argv[:1] + ["/nonexistent", "1"], sys.argv[1:]  # onekp parses argv at import
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import onekp, metrics, grid, tree_free as tf
from njm_v2 import connected

HERE = os.path.dirname(os.path.abspath(__file__))
SET = os.environ.get("EXTRA_SET", "njm_clade")
BASE = f"{HERE}/data/full/{SET}"
ASTEROID = f"{HERE}/bin/asteroid_v1.0_start"
ASTRAL4 = os.path.join(os.path.dirname(sys.executable), "astral4")
METHODS = ["bionjs", "mvrs", "astrid2p", "astrid2", "tri", "asteroid_r0", "astral4", "mf", "ae"]


def run_one(job):
    d, methods = job
    name = os.path.basename(d)
    path = f"{d}/x.json"
    out = json.load(open(path)) if os.path.exists(path) else {"run": name, "score": {}, "secs": {}, "fail": {}}
    row = json.load(open(f"{d}/row.json"))
    out.update({k: row[k] for k in ("variant", "level", "cond", "ils", "rep") if k in row}, gt=row["gt"])
    taxa = open(f"{d}/m.D.csv").readline().strip().split(",")[1:]
    true, genes = f"{d}/species.tre", f"{d}/genes.tre"
    D, _ = onekp.matrix(genes, taxa)
    out.setdefault("matrix", {"connected": connected(D)})
    pre = f"{d}/x"
    for m in [m for m in methods if m not in out["score"]]:
        t = time.time()
        if m in ("bionjs", "mvrs"):
            tre = f"{d}/m.{m}.tre"
            if not metrics.ok(tre):
                out["fail"][m] = "R error"
        elif m in ("astrid2p", "astrid2"):
            tre = f"{pre}.{m}.tre"
            if grid.run_astrid2(grid.ASTRID2[m], genes, tre) is None:
                out["fail"][m] = "ASTRID-2 returned an error"
        elif m == "tri":
            F, fb = tf.triangle_fill(D)
            out.setdefault("info", {})["tri_fallback_pairs"] = int(fb)
            tre = tf.fastme(F, taxa, f"{pre}.tri")
        elif m == "asteroid_r0":
            r = subprocess.run([ASTEROID, "-i", genes, "-p", f"{pre}.ast_r0", "-r", "0"], capture_output=True, text=True)
            tre = f"{pre}.ast_r0.bestTree.newick"
            if not metrics.ok(tre):
                out["fail"][m] = "asteroid -r 0: " + (r.stderr or r.stdout)[-200:].strip()
        elif m == "astral4":
            tre = f"{pre}.astral4.tre"
            subprocess.run([ASTRAL4, "-t", "1", "-i", genes, "-o", tre], capture_output=True)
        elif m in ("ae", "mf"):
            F, info = tf.bb_fill(D, m, f"{pre}.{m}", int(name.split("_")[1]))
            out.setdefault("info", {})[m] = info
            tre = tf.fastme(F, taxa, f"{pre}.{m}.fme") if F is not None else None
        if m not in ("bionjs", "mvrs"):
            out["secs"][m] = round(time.time() - t, 2)
        out["score"][m] = metrics.fn_fp(tre, true, taxa)
        if out["score"][m] == "FAIL" and m not in out["fail"]:
            out["fail"][m] = "no tree written"
        json.dump(out, open(path, "w"), indent=1)
    json.dump(out, open(path, "w"), indent=1)
    print(json.dumps({"run": name, "nRF": {k: v if v == "FAIL" else v["nRF"] for k, v in out["score"].items()}}), flush=True)
    return out


def main():
    methods = ARGS[0].split(",") if ARGS else METHODS
    workers = int(ARGS[1]) if len(ARGS) > 1 else 4
    dirs = sorted(f"{BASE}/{x}" for x in os.listdir(BASE) if os.path.exists(f"{BASE}/{x}/row.json"))
    only = os.environ.get("CL_ONLY")
    if only:
        dirs = [x for x in dirs if os.path.basename(x) in only.split(",")]
    print(len(dirs), "run dirs", flush=True)
    with Pool(workers) as pool:
        rows = pool.map(run_one, [(x, methods) for x in dirs])
    if not only:
        json.dump(rows, open(f"{HERE}/results/full/{SET}_extra.json", "w"), indent=1)


if __name__ == "__main__":
    main()
