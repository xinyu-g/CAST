"""M2 (robust four-point completion) on NJMerge, the hard case for it.

set10 gave M2 a witness quartet for all 57 saturated pairs, because only 1.56 percent of cells were missing.
Study-combination missingness is the opposite: at c8 about 80 percent of cells are missing and every missing pair
is between groups, so usable witness quartets are scarce. That is exactly where the strict four-point completion
(ape::additive) failed on every NJMerge run, and where M2's fallback rate decides whether the robust version is
any better.

Reads the fixed matrix written by njm_v2.py (v2.D.csv) so the rows pair with the rerun. For each run dir:
  tri        triangle fill + FastME (the reference fill)
  m2         median four-point fill, triangle fill as the fallback, + FastME
  m2_strict  four-point fill with NO fallback: cells without a witness quartet stay missing, so FastME sees an
             incomplete matrix and fails exactly as ape::additive does. Measures how often the classical rule
             is even applicable.
  cast_m2    Asteroid started from the m2 tree, to see whether the fill matters once the search runs

  python m2_eval.py [conds] [workers]   ->  results/full/m2_njm.json
"""
import json, os, re, subprocess, sys, time
from multiprocessing import Pool
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv, ARGS = sys.argv[:1] + ["/nonexistent", "1"], sys.argv[1:]
sys.path.insert(0, HERE)
import onekp, metrics, tree_free as tf  # noqa: E402
from m2_fill import fourpoint_fill  # noqa: E402

BASE = f"{HERE}/data/full/njm"
ASTEROID = f"{HERE}/bin/asteroid_v1.0_start"


def run_one(d):
    name = os.path.basename(d)
    taxa = tf.read_taxa(d)
    true = f"{d}/species.tre"
    D = tf.read_csv(f"{d}/v2.D.csv")
    off = ~np.eye(len(D), dtype=bool)
    out = {"run": name, "missing_frac": round(float(np.isnan(D[off]).mean()), 4), "score": {}, "secs": {}}

    t = time.time()
    tri, tri_fb = tf.triangle_fill(D)
    out["score"]["tri"] = metrics.fn_fp(tf.fastme(tri, taxa, f"{d}/m2.tri"), true, taxa)
    out["secs"]["tri"] = round(time.time() - t, 2)

    t = time.time()
    F, filled, fb = fourpoint_fill(D, fallback=tri)
    miss = int(np.isnan(D[off]).sum() // 2)
    out["m2"] = {"missing_pairs": miss, "filled": filled, "no_witness": fb,
                 "witness_frac": round(filled / miss, 4) if miss else None}
    out["score"]["m2"] = metrics.fn_fp(tf.fastme(F, taxa, f"{d}/m2.m2"), true, taxa)
    out["secs"]["m2"] = round(time.time() - t, 2)

    S, _, _ = fourpoint_fill(D, fallback=None)
    out["score"]["m2_strict"] = (metrics.fn_fp(tf.fastme(S, taxa, f"{d}/m2.strict"), true, taxa)
                                 if not np.isnan(S[off]).any() else "FAIL")

    t = time.time()
    st = f"{d}/m2.m2.tre"
    if metrics.ok(st):
        subprocess.run([ASTEROID, "-i", f"{d}/genes.tre", "-p", f"{d}/m2.cast", "-t", st], capture_output=True)
        out["score"]["cast_m2"] = metrics.fn_fp(f"{d}/m2.cast.bestTree.newick", true, taxa)
    out["secs"]["cast_m2"] = round(time.time() - t, 2)

    json.dump(out, open(f"{d}/m2.json", "w"), indent=1)
    print(json.dumps({"run": name, "witness_frac": out["m2"]["witness_frac"],
                      "nRF": {k: v if v == "FAIL" else v["nRF"] for k, v in out["score"].items()}}), flush=True)
    return out


def main():
    conds = ARGS[0].split(",") if ARGS else ["c2", "c4", "c8"]
    workers = int(ARGS[1]) if len(ARGS) > 1 else 4
    pat = re.compile(r"^(10M|500K)_\d+_(est|true)_(" + "|".join(conds) + r")$")
    dirs = sorted(f"{BASE}/{x}" for x in os.listdir(BASE)
                  if pat.match(x) and os.path.exists(f"{BASE}/{x}/v2.D.csv"))
    print(len(dirs), "run dirs", flush=True)
    with Pool(workers) as pool:
        rows = pool.map(run_one, dirs)
    json.dump(rows, open(f"{HERE}/results/full/m2_njm.json", "w"), indent=1)
    print("wrote results/full/m2_njm.json", flush=True)


if __name__ == "__main__":
    main()
