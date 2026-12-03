"""ASTRAL-IV (ASTER v1.23.4.6, defaults, one thread) on the ASTRAL-II 201-taxon runs, next to ASTRAL-III.

ASTRAL-IV reads the gene trees, so the matrix root bug does not affect it. Output tree
a4.astral4.tre in each run dir (nothing else is touched); rows with nRF, nFN and nFP (nQD with ASTRAL4_NQD=1) for ASTRAL-IV and the
existing ASTRAL-III tree (m.astral.tre; nQD from row.json) go to results/full/astral2_astral4.json.

  python astral4_run.py [workers]
"""
import json, os, re, subprocess, sys, time
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import metrics, tree_free as tf

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = f"{HERE}/data/full/astral2"
ASTRAL4 = os.path.join(os.path.dirname(sys.executable), "astral4")


def one(name):
    d = f"{BASE}/{name}"
    taxa, true = tf.read_taxa(d), f"{d}/species.tre"
    out = f"{d}/a4.astral4.tre"
    secs = None  # None: tree from an earlier call, so no time recorded
    if not metrics.ok(out):
        t = time.time()
        subprocess.run([ASTRAL4, "-t", "1", "-i", f"{d}/genes.tre", "-o", out], capture_output=True)
        secs = round(time.time() - t, 1)
    # nRF, nFN, nFP only: nQD at 201 taxa takes minutes per tree; add it later with ASTRAL4_NQD=1 on an idle machine
    nqd = os.environ.get("ASTRAL4_NQD") == "1"
    sc = lambda f: "FAIL" if not metrics.ok(f) else \
        metrics.fn_fp(f, true, taxa) | ({"nQD": metrics.score(f, true, taxa)["nQD"]} if nqd else {})
    ils, rep, gt, cond = name.split("_")
    a3 = json.load(open(f"{d}/row.json"))["score"]["astral"]  # nRF and nQD of m.astral.tre, already scored
    a3 = a3 if a3 == "FAIL" else a3 | metrics.fn_fp(f"{d}/m.astral.tre", true, taxa)
    row = {"run": name, "ils": ils, "rep": int(rep), "cond": cond, "secs_astral4": secs,
           "astral4": sc(out), "astral3": a3}
    print(json.dumps({"run": name, "astral4": row["astral4"] if row["astral4"] == "FAIL" else row["astral4"]["nRF"],
                      "astral3": row["astral3"] if row["astral3"] == "FAIL" else row["astral3"]["nRF"], "secs": secs}), flush=True)
    return row


if __name__ == "__main__":
    names = sorted(x for x in os.listdir(BASE) if re.match(r"^(high|low)_\d+_est_(full|c2|c4|c8|u2)$", x))
    print(len(names), "run dirs", flush=True)
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 2) as p:
        rows = p.map(one, names)
    json.dump(rows, open(f"{HERE}/results/full/astral2_astral4.json", "w"), indent=1)
