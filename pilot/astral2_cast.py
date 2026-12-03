"""Current two-start CAST (cast.py) on the ASTRAL-II 201-taxon datasets (2026-11-25).

The 2026-11-03 run (astral2.py) predates two-start CAST and has only the single-start "two-stage" method. This script
runs cast.py on each dataset's genes.tre (data/full/astral2/<run>/) and scores CAST, CAST-SP, CAST-Cal, ASTRID-SP,
ASTRID-Cal and, from the same directory, ASTRAL-III (m.astral.tre) and ASTRAL-IV (a4.astral4.tre), all with
metrics.fn_fp against species.tre. Shared machines: nice 19, one thread, and a job starts only when the 1-minute load
leaves MIN_IDLE cores idle.

  python astral2_cast.py [workers]  ->  <run>/c.* , results/full/astral2_cast.json
"""
import glob, json, os, subprocess, sys, time
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import metrics

WORKERS = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 4
MIN_IDLE = int(os.environ.get("MIN_IDLE", "2"))
D = f"{HERE}/data/full/astral2"
RES = f"{HERE}/results/full/astral2_cast.json"


def taxa_of(tree_file):
    import dendropy
    return sorted(l.taxon.label for l in dendropy.Tree.get(path=tree_file, schema="newick").leaf_node_iter())


def run_one(d):
    out = f"{d}/c.row.json"
    if os.path.exists(out):
        return json.load(open(out))
    while os.getloadavg()[0] > os.cpu_count() - MIN_IDLE:
        time.sleep(60)
    t = time.time()
    r = subprocess.run([sys.executable, f"{HERE}/cast.py", f"{d}/genes.tre", f"{d}/c"], capture_output=True, text=True)
    secs = round(time.time() - t, 2)
    sfile, taxa = f"{d}/species.tre", taxa_of(f"{d}/species.tre")
    trees = {"cast": "c.cast.tre", "cast_sp": "c.cast_sp.bestTree.newick", "cast_cal": "c.cast_cal.bestTree.newick",
             "astrid_sp": "c.sp.tre", "astrid_cal": "c.cal.tre", "astral": "m.astral.tre", "astral4": "a4.astral4.tre",
             "twostage": "m.twostage.bestTree.newick"}
    ils, rep, gt, cond = os.path.basename(d).split("_")
    row = {"run": os.path.basename(d), "ils": ils, "rep": int(rep), "gt": gt, "cond": cond, "secs_cast": secs,
           "fail": (r.stderr or r.stdout)[-300:] if r.returncode else None,
           "pick": json.load(open(f"{d}/c.cast.json"))["pick"] if os.path.exists(f"{d}/c.cast.json") else None,
           "score": {m: metrics.fn_fp(f"{d}/{f}", sfile, taxa) for m, f in trees.items()}}
    json.dump(row, open(out, "w"), indent=1)
    print(json.dumps({k: row[k] for k in ("run", "secs_cast", "pick")} |
                     {m: (v if v == "FAIL" else v["nRF"]) for m, v in row["score"].items()}), flush=True)
    return row


def main():
    os.nice(19)
    dirs = sorted(d for d in glob.glob(f"{D}/*_*_*_*") if os.path.isfile(f"{d}/genes.tre"))
    with Pool(WORKERS) as pool:
        rows = pool.map(run_one, dirs, chunksize=1)
    os.makedirs(os.path.dirname(RES), exist_ok=True)
    json.dump(rows, open(RES, "w"), indent=1)


if __name__ == "__main__":
    main()
