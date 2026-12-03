"""CAST-Tri on the 1000-taxon NJMerge data (2026-12-01), the 1000-taxon counterpart of tri_start.py.

For each dataset of the report (study combination and random studies with backbone 20: reps 1-5; fragmentary taxa
and clade-based deletion: reps 1-2; both heights, estimated gene trees, ASTRAL-III finished), the triangle fill of
m.D.npy (tree_free.triangle_fill) gives the Tri-tree (FastME, tree_free.fastme), and Asteroid -t runs from it under
a memory-only guard (asteroid_from). The SP and Cal searches are those of the main runs (m.cast_sp.*,
m.cast_cal.*, same Linux Asteroid build), so all comparisons are paired.
  CAST3 = best Asteroid score of SP, Cal and Tri (ties: Cal, then SP, then Tri, as tri_start.py)
Outputs: <run>/tri3.* (existing files untouched), rows in results/full/tri1000.jsonl (finished runs skipped).
  CORES=3,7,9,11,19,21 nohup python tri1000.py > logs_tri1000.txt 2>&1 &
"""
import json, os, sys, time
sys.argv_saved = sys.argv[:]
sys.argv = [sys.argv[0], "/nonexistent", "1"]  # njm1000_pilot parses argv at import
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
from multiprocessing import Pool, current_process  # noqa: E402
import fcntl, subprocess  # noqa: E402
from njm1000_pilot import ASTEROID, asteroid_mem_gb, mem_available_gb, metrics, tf  # noqa: E402

BASE = f"{HERE}/data/full/njm1000"
OUT = f"{HERE}/results/full/tri1000.jsonl"
CORES = [int(c) for c in os.environ.get("CORES", "3,7,9,11,19,21").split(",")]
ORDER = ["B1", "B2", "B3", "O1", "OB1", "OB2", "OB3", "c8", "c4", "c2", "r8s", "r4s", "r2s", "f25", "f50", "f75"]
REPS = {"c": range(1, 6), "r": range(1, 6), "f": range(1, 3), "B": range(1, 3), "O": range(1, 3)}


def init():
    core = CORES[(current_process()._identity[0] - 1) % len(CORES)]
    os.sched_setaffinity(0, {core})
    os.nice(19)
    os.environ["OMP_NUM_THREADS"] = "1"


def asteroid_from(genes, start, prefix):
    """Asteroid -t start under a memory-only guard (as retime1000.py): the pilot's two shared slots are held by
    long queue runs, so this run waits only until MemAvailable exceeds the estimate plus 40 GB (lock held 180 s)."""
    need = min(asteroid_mem_gb(genes), 400.0)
    with open(f"{BASE}/.tri1000_mem", "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        while mem_available_gb() < need + 40:
            time.sleep(60)
        p = subprocess.Popen([ASTEROID, "-i", genes, "-p", prefix, "-t", start],
                             stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
        try:
            p.wait(timeout=180)
        except subprocess.TimeoutExpired:
            pass
        fcntl.flock(lk, fcntl.LOCK_UN)
    _, err = p.communicate()
    if p.returncode != 0:
        raise RuntimeError(f"asteroid exit {p.returncode}: {err[-300:]}")
    return f"{prefix}.bestTree.newick", score_file(f"{prefix}.scores.txt")


def score_file(f):
    return float(open(f).read().split()[0])


def run_one(run):
    d = f"{BASE}/{run}"
    row = json.load(open(f"{d}/row.json"))
    taxa = open(f"{d}/m.D.csv").readline().strip().split(",")[1:]
    sfile, genes, pre = f"{d}/species.tre", f"{d}/genes.tre", f"{d}/tri3"
    D = np.load(f"{d}/m.D.npy")
    out = {"run": run, "cond": row["cond"], "ils": row["ils"], "rep": row["rep"]}
    t = time.time()
    T, fb = tf.triangle_fill(D)
    start = f"{pre}.tri.tre"
    if not metrics.ok(start):  # reuse a Tri-tree built by an earlier start of this script
        start = tf.fastme(T, taxa, f"{pre}.tri")
    out["tri_fallback"] = int(fb)
    out["secs_stage1"] = round(time.time() - t, 1)
    if start is None:
        out["fail"] = "fastme"
        return out
    out["trifill"] = metrics.fn_fp(start, sfile, taxa)["nRF"]
    t = time.time()
    tre, sc = asteroid_from(genes, start, f"{pre}.cast_tri")
    out["secs_asteroid"] = round(time.time() - t, 1)
    out["cast_tri"] = metrics.fn_fp(tre, sfile, taxa)["nRF"]
    scores = {"tri": sc, "sp": score_file(f"{d}/m.cast_sp.scores.txt"), "cal": score_file(f"{d}/m.cast_cal.scores.txt")}
    out["asteroid"] = scores
    out["pick3"] = max(("cal", "sp", "tri"), key=lambda s: scores[s])  # max keeps the first of tied values
    for m in ("cast", "cast_sp", "cast_cal", "astrid_sp", "astrid_cal", "astral"):
        out[m] = row["score"][m]["nRF"]
    out["cast3"] = {"tri": out["cast_tri"], "sp": out["cast_sp"], "cal": out["cast_cal"]}[out["pick3"]]
    json.dump(out, open(f"{pre}.json", "w"), indent=1)
    return out


def runs():
    done = set()
    if os.path.exists(OUT):
        done = {json.loads(l)["run"] for l in open(OUT) if "cast_tri" in l}
    out = []
    for cond in ORDER:
        for ils in ("10M", "500K"):
            for rep in REPS[cond[0]]:
                run = f"{ils}_{rep}_est_{cond}"
                d = f"{BASE}/{run}"
                if run in done or not os.path.exists(f"{d}/row.json"):
                    continue
                sc = json.load(open(f"{d}/row.json"))["score"]
                if all(m in sc for m in ("astral", "cast_sp", "cast_cal")):
                    out.append(run)
    return out


if __name__ == "__main__":
    jobs = runs()
    print(len(jobs), "runs on cores", CORES, flush=True)
    with Pool(len(CORES), initializer=init) as pool, open(OUT, "a") as f:
        for r in pool.imap_unordered(run_one, jobs, chunksize=1):
            f.write(json.dumps(r) + "\n"); f.flush()
            print(json.dumps(r), flush=True)
    open(f"{HERE}/tri1000.done", "w").write(time.ctime() + "\n")
