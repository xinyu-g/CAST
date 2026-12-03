"""NJMerge rerun after the matrix fix, for the revised proposal (fourth revision).

onekp.matrix counted a degree-2 root as an internal node until 2026-11-08. This script recomputes ASTRID's matrix
with the fixed function for all 200 NJMerge datasets (10M/500K x reps 1-10 x est/true x full/c2/c4/c8/u2) and reruns
every method that reads the matrix. Methods that read the gene trees themselves (ASTRAL-III, Asteroid with 10
random starts, ASTRID-2 released and fixed) are unaffected; their trees are rescored from the run dir.

  njs, bionjs, mvrs   ape NJ*, BioNJ*, MVR* (V = 1/N)
  calfill             calibrated fill-in = CAST stage 1 (corrected.astrid_py: UPGMA*, two calibrated rounds)
  cast                Asteroid -t started from the calfill tree
  tri                 triangle fill (JolyTree rule) + FastME NNI + SPR
  ae, mf              Bhattacharjee & Bayzid 2020 autoencoder / matrix factorization + FastME NNI + SPR
  asteroid_r0         Asteroid v1.0 with -r 0: one search started from Asteroid's own ASTRID tree (no -t)
  astral4             ASTRAL-IV (ASTER v1.23.4.6, defaults, one thread); reads the gene trees, added at the reviewer's
                      question about the newest ASTRAL
New files use the prefix "v2." in each run dir; row.json and the m.* files are not touched. Scores are nRF, nFN, nFP
(metrics.fn_fp). For every dataset the script also records whether the graph of observed pairs is connected.

  python njm_v2.py [methods] [workers]     ->  results/full/njm_v2.json
"""
import json, os, re, subprocess, sys, time
from multiprocessing import Pool
import numpy as np
sys.argv, ARGS = sys.argv[:1] + ["/nonexistent", "1"], sys.argv[1:]  # onekp parses argv at import
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import onekp, pilot, metrics, corrected as co, tree_free as tf

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = f"{HERE}/data/full/njm"
ASTEROID = f"{HERE}/bin/asteroid_v1.0_start"
METHODS = ["njs", "bionjs", "mvrs", "calfill", "cast", "tri", "ae", "mf", "astral4", "asteroid_r0"]
ASTRAL4 = os.path.join(os.path.dirname(sys.executable), "astral4")
REUSED = {"astral": "m.astral.tre", "asteroid": "m.asteroid.bestTree.newick", "astrid2": "m.astrid2.tre",
          "astrid2p": "m.astrid2p.tre"}


def connected(D):
    O = ~np.isnan(D)
    seen, stack = {0}, [0]
    while stack:
        u = stack.pop()
        for v in np.where(O[u])[0]:
            if v not in seen:
                seen.add(v); stack.append(v)
    return len(seen) == len(D)


def run_one(job):
    d, methods = job
    name = os.path.basename(d)
    path = f"{d}/v2.json"
    out = json.load(open(path)) if os.path.exists(path) else {"run": name, "score": {}, "secs": {}, "fail": {}}
    taxa = tf.read_taxa(d)
    true = f"{d}/species.tre"
    D, N = onekp.matrix(f"{d}/genes.tre", taxa)
    if "matrix" not in out:
        co.write_csv(f"{d}/v2.D.csv", D, taxa)
        off = ~np.eye(len(D), dtype=bool)
        out["matrix"] = {"missing_frac": round(float(np.isnan(D[off]).mean()), 4), "connected": connected(D)}
    for m, f in REUSED.items():
        out["score"].setdefault(m, metrics.fn_fp(f"{d}/{f}", true, taxa))
    pre = f"{d}/v2"
    todo = [m for m in methods if m not in out["score"]]
    trees = {}
    if {"njs", "bionjs", "mvrs"} & set(todo):
        t = time.time()
        trees |= pilot.distance_methods(D, N, taxa, pre)
        out["secs"]["ape_all"] = round(time.time() - t, 2)
    for m in todo:
        t = time.time()
        if m in ("njs", "bionjs", "mvrs"):
            tre = trees.get(m)
            if tre is None:
                out["fail"][m] = "R error" + ("" if out["matrix"]["connected"] else " (observed pairs disconnected)")
        elif m == "calfill":
            tre = co.astrid_py(D, taxa, f"{pre}.calfill")
        elif m == "cast":
            st = f"{pre}.calfill.spr.tre"
            if not metrics.ok(st):
                st = co.astrid_py(D, taxa, f"{pre}.calfill")
            subprocess.run([ASTEROID, "-i", f"{d}/genes.tre", "-p", f"{pre}.cast", "-t", st], capture_output=True)
            tre = f"{pre}.cast.bestTree.newick"
        elif m == "tri":
            F, fb = tf.triangle_fill(D)
            out.setdefault("info", {})["tri_fallback_pairs"] = int(fb)
            tre = tf.fastme(F, taxa, f"{pre}.tri")
        elif m == "asteroid_r0":
            r = subprocess.run([ASTEROID, "-i", f"{d}/genes.tre", "-p", f"{pre}.ast_r0", "-r", "0"], capture_output=True, text=True)
            tre = f"{pre}.ast_r0.bestTree.newick"
            if not metrics.ok(tre):
                out["fail"][m] = "asteroid -r 0: " + (r.stderr or r.stdout)[-200:].strip()
        elif m == "astral4":
            tre = f"{pre}.astral4.tre"
            subprocess.run([ASTRAL4, "-t", "1", "-i", f"{d}/genes.tre", "-o", tre], capture_output=True)
        elif m in ("ae", "mf"):
            F, info = tf.bb_fill(D, m, f"{pre}.{m}", int(name.split("_")[1]))
            out.setdefault("info", {})[m] = info
            tre = tf.fastme(F, taxa, f"{pre}.{m}.fme") if F is not None else None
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
    dirs = sorted(f"{BASE}/{x}" for x in os.listdir(BASE) if re.match(r"^(10M|500K)_\d+_(est|true)_(full|c2|c4|c8|u2)$", x))
    only = os.environ.get("V2_ONLY")
    if only:
        dirs = [x for x in dirs if os.path.basename(x) in only.split(",")]
    print(len(dirs), "run dirs", flush=True)
    with Pool(workers) as pool:
        rows = pool.map(run_one, [(x, methods) for x in dirs])
    if not only:
        json.dump(rows, open(f"{HERE}/results/full/njm_v2.json", "w"), indent=1)


if __name__ == "__main__":
    main()
