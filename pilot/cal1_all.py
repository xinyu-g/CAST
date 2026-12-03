"""One-round ASTRID-Cal everywhere the proposal uses it (2026-11-09; cal_oneround.py showed the second round adds
nothing). ASTRID-Cal = UPGMA*, one calibrated fill, one FastME with NNI + SPR; CAST-Cal = Asteroid -t from it;
CAST = CAST-SP or CAST-Cal, whichever has the better Asteroid score (CAST-SP trees from earlier runs).
Also, on NJMerge only, raw1 = the same one-round procedure with ASTRID-2's uncalibrated fill (raw internode
distance), to ask whether ASTRID-2's second round matters.

Sets: njm (data/full/njm, 200 dirs, matrix v2.D.csv, CAST-SP = v2.cast_sp), rand (data/full/njm_rand, m.D.csv,
CAST-SP = m.cast_sp), frag (data/full/njm_frag, m.D.csv, CAST-SP = m.cast_sp).

  python cal1_all.py [workers]   ->  cal1.json per dir, results/full/cal1_all.json
"""
import json, os, re, subprocess, sys
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import metrics, corrected as co, tree_free as tf

HERE = os.path.dirname(os.path.abspath(__file__))
ASTEROID = f"{HERE}/bin/asteroid_v1.0_start"
SETS = {"njm": (f"{HERE}/data/full/njm", "v2", r"^(10M|500K)_\d+_(est|true)_(full|u2|c2|c4|c8)$"),
        "rand": (f"{HERE}/data/full/njm_rand", "m", r"^(10M|500K)_\d+_(est|true)_r\d$"),
        "frag": (f"{HERE}/data/full/njm_frag", "m", r"^(10M|500K)_\d+_(est|true)_f\d+$")}
score_of = lambda f: float(open(f).read().split()[0])


def run_one(job):
    ds, d, px = job
    path = f"{d}/cal1.json"
    if os.path.exists(path):
        return json.load(open(path))
    taxa = open(f"{d}/{px}.D.csv").readline().strip().split(",")[1:]
    D = tf.read_csv(f"{d}/{px}.D.csv")
    s = f"{d}/species.tre"
    pre = f"{d}/cal1"
    up = f"{pre}.upgma.tre"
    open(up, "w").write(co.upgma_star(D, taxa) + "\n")
    T = co.internode(up, taxa)
    out = {"set": ds, "run": os.path.basename(d), "score": {}, "asteroid_score": {}}
    fills = {"astrid_cal": co.calibrated_fill(D, T)}
    if ds == "njm":
        fills["raw1"] = T
    for m, fv in fills.items():
        F = np.where(np.isnan(D), fv, D)
        np.fill_diagonal(F, 0)
        tree = tf.fastme(F, taxa, f"{pre}.{m}")  # NNI + SPR
        out["score"][m] = metrics.score(tree, s, taxa)
    subprocess.run([ASTEROID, "-i", f"{d}/genes.tre", "-p", f"{pre}.cast_cal", "-t", f"{pre}.astrid_cal.tre"], capture_output=True)
    out["score"]["cast_cal"] = metrics.score(f"{pre}.cast_cal.bestTree.newick", s, taxa)
    sc = {"cast_cal": score_of(f"{pre}.cast_cal.scores.txt"), "cast_sp": score_of(f"{d}/{px}.cast_sp.scores.txt")}
    out["asteroid_score"] = sc
    out["pick"] = max(sc, key=sc.get)  # higher is better
    best = f"{pre}.cast_cal.bestTree.newick" if out["pick"] == "cast_cal" else f"{d}/{px}.cast_sp.bestTree.newick"
    out["score"]["cast"] = metrics.score(best, s, taxa)
    for m, v in out["score"].items():
        if v != "FAIL":
            v |= metrics.fn_fp({"cast": best, "cast_cal": f"{pre}.cast_cal.bestTree.newick"}.get(m, f"{pre}.{m}.tre"), s, taxa)
    json.dump(out, open(path, "w"), indent=1)
    print(json.dumps({"run": f"{ds}/{out['run']}", "pick": out["pick"],
                      "nRF": {m: v if v == "FAIL" else v["nRF"] for m, v in out["score"].items()}}), flush=True)
    return out


if __name__ == "__main__":
    jobs = [(ds, f"{b}/{x}", px) for ds, (b, px, pat) in SETS.items() for x in sorted(os.listdir(b)) if re.match(pat, x)]
    print(len(jobs), "datasets", flush=True)
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as pool:
        rows = pool.map(run_one, jobs)
    json.dump(rows, open(f"{HERE}/results/full/cal1_all.json", "w"), indent=1)
