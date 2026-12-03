"""Reproduce B&B 2020 Table 3 (201 taxa, TN93) with their AE and MF imputers.

Run with the cs581pilot python through the no-space symlink:
    python /tmp/proj_pilot/bb2020/repro.py G REPS LEVELS METHODS [ae_epochs]
e.g. python /tmp/proj_pilot/bb2020/repro.py 1 01 400,10100 ae
G: genes per block (block 1 = genes 1..G, block 2 = genes G+1..2G); REPS: comma list or a-b range of 2-digit reps; LEVELS: missing-pair counts from common.LEVELS;
METHODS: comma list of ae, mf, tri (triangle fill), complete (FastME on the matrix with no deletion).
Rows are appended to results/full/bb2020_repro_g<G>.json (one row per G, rep, level, method); finished rows are skipped.
"""
import json, os, subprocess, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import common as C
sys.path.insert(0, C.PILOT)
import metrics

BB_PY = os.path.expanduser("~/miniconda3/envs/bb2020/bin/python")
OUT = None  # set per G in main(): results/full/bb2020_repro_g<G>.json, so queues for different G can run in parallel
DATA = os.path.join(C.PILOT, "data", "bb2020")

def reps_arg(s):
    if "-" in s:
        a, b = map(int, s.split("-")); return [f"{r:02d}" for r in range(a, b + 1)]
    return s.split(",")

def load():
    return json.load(open(OUT)) if os.path.exists(OUT) else []

def save(rows):
    tmp = OUT + ".tmp"; json.dump(rows, open(tmp, "w"), indent=1); os.replace(tmp, OUT)

def run(g, rep, level, method, ae_epochs, genes_cache):
    if rep not in genes_cache:
        genes_cache.clear(); genes_cache[rep] = C.read_genes(rep, k=2 * g)
    taxa, genes = genes_cache[rep]
    n = len(taxa)
    d = os.path.join(DATA, f"g{g}", f"{rep}_{level}"); os.makedirs(d, exist_ok=True)
    if method == "complete":
        D = C.tn93(np.hstack(genes[:2 * g]))
        imp, secs, extra = D, 0.0, {}
    else:
        n1, n2 = C.LEVELS[level]
        drop1, drop2 = C.block_mask(n, n1, n2, seed=int(rep) * 100003 + level)
        D = C.tn93(C.build_alignment(genes, drop1, drop2, g))
        nmiss = int(np.isnan(D).sum() // 2)
        assert nmiss == level, (nmiss, level)
        np.save(f"{d}/D.npy", D)
        if method == "tri":  # JolyTree triangle fill (tree_free.triangle_fill), for context
            import tree_free
            t0 = time.time(); imp, fb = tree_free.triangle_fill(D); secs = time.time() - t0
            tre, fm_secs = C.fastme(imp, taxa, f"{d}/tri")
            return {"g": g, "rep": rep, "level": level, "method": method, "status": "ok",
                    **metrics.score(tre, C.species_tree(rep), taxa), "seconds": round(secs, 1),
                    "fastme_seconds": round(fm_secs, 2), "fallback_pairs": int(fb)}
        script = os.path.join(C.HERE, f"{method}.py")
        args = [BB_PY, "-I", script, f"{d}/D.npy", f"{d}/{method}.npy", str(int(rep))]
        if method == "ae" and ae_epochs:
            args.append(str(ae_epochs))
        t0 = time.time()
        r = subprocess.run(args, capture_output=True, text=True)
        secs = time.time() - t0
        open(f"{d}/{method}.log", "w").write(r.stdout + r.stderr)
        if r.returncode != 0:
            return {"g": g, "rep": rep, "level": level, "method": method, "status": "FAIL", "seconds": round(secs, 1)}
        imp = np.load(f"{d}/{method}.npy")
        done = [l for l in r.stdout.splitlines() if l.endswith("seconds") or "_DONE" in l]
        extra = {"done": done[-1] if done else ""}
        miss = np.isnan(D)
        extra["imputed_min"] = round(float(imp[miss].min()), 4)
        extra["imputed_max"] = round(float(imp[miss].max()), 4)
    tre, fm_secs = C.fastme(imp, taxa, f"{d}/{method}")
    sc = metrics.score(tre, C.species_tree(rep), taxa)
    return {"g": g, "rep": rep, "level": level, "method": method, "status": "ok", **sc,
            "seconds": round(secs, 1), "fastme_seconds": round(fm_secs, 2), **extra}

def main():
    global OUT
    g = int(sys.argv[1])
    OUT = os.path.join(C.PILOT, "results", "full", f"bb2020_repro_g{g}.json")
    reps, levels, methods = reps_arg(sys.argv[2]), [int(x) for x in sys.argv[3].split(",")], sys.argv[4].split(",")
    ae_epochs = int(sys.argv[5]) if len(sys.argv) > 5 else None
    rows, cache = load(), {}
    for rep in reps:
        for level in levels:
            for m in methods:
                lv = 0 if m == "complete" else level
                if any(r.get("g", 1) == g and r["rep"] == rep and r["level"] == lv and r["method"] == m for r in rows):
                    continue
                row = run(g, rep, lv, m, ae_epochs, cache)
                if ae_epochs and m == "ae":
                    row["epochs_arg"] = ae_epochs
                print(json.dumps(row), flush=True)
                if not ae_epochs:  # short test runs are printed, not stored
                    rows = load(); rows.append(row); save(rows)

if __name__ == "__main__":
    main()
