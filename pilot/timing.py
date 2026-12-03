"""Running time of the Table 2 methods on the NJMerge datasets, one job at a time on one pinned core (2026-11-23).

Uses the gene-tree files the njm_genes.py sweep wrote (data/full/njm_g<NG>/<run>/genes.tre). Each dataset is copied to
a fresh directory (no cached gene matrices) and every method runs alone, pinned to core CORE with taskset, so the
times are single-core wall-clock seconds. ASTRAL-III's JVM and ASTRAL-IV therefore get one core, like the others.
  cast        cast.py end to end (gene-tree distances, both fills, FastME, Asteroid -t from each start)
  astral      ASTRAL-III 5.7.8 (java -Xmx8g)
  astral4     ASTRAL-IV (ASTER 1.23) -t 1
  asteroid    Asteroid v1.0 -r 10;  asteroid_r0  Asteroid -r 0
  astrid2p    ASTRID-2 with the bug fix
  ape         NJ*, BioNJ* and MVR* in one R call on the sweep's average matrix (matrix construction not included)
Shared machine: nice 19; before every job the script waits until the 1-minute load is <= MAX_LOAD (default 2), and it
records the load at the start and end of each job so busy-period timings can be flagged.

  python timing.py [NGs] [conds] [reps]  ->  data/full/timing/<NG>_<run>/, results/full/timing.json
"""
import json, os, shutil, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
NGS = [int(x) for x in (sys.argv[1] if len(sys.argv) > 1 else "200,500,1000").split(",")]
CONDS = (sys.argv[2] if len(sys.argv) > 2 else "full,c4,c8").split(",")
REPS = range(1, 1 + int(sys.argv[3] if len(sys.argv) > 3 else 3))
CORE = os.environ.get("CORE", "27")
MAX_LOAD = float(os.environ.get("MAX_LOAD", "2"))
OUT = f"{HERE}/data/full/timing"
RES = f"{HERE}/results/full/timing.json"
PY = sys.executable
BIN = os.path.dirname(PY)
ASTRAL3 = ["java", "-Xmx8g", "-jar", f"{sys.prefix}/share/astral-tree-5.7.8-1/astral.5.7.8.jar"]


def cmds(d):
    g = f"{d}/genes.tre"
    return {
        "cast": [PY, f"{HERE}/cast.py", g, f"{d}/m"],
        "astral": ASTRAL3 + ["-i", g, "-o", f"{d}/m.astral.tre"],
        "astral4": [f"{BIN}/astral4", "-t", "1", "-i", g, "-o", f"{d}/m.astral4.tre"],
        "asteroid": [f"{HERE}/bin/asteroid_v1.0_start", "-i", g, "-p", f"{d}/m.asteroid", "-r", "10"],
        "asteroid_r0": [f"{HERE}/bin/asteroid_v1.0_start", "-i", g, "-p", f"{d}/m.ast_r0", "-r", "0"],
        "astrid2p": [f"{HERE}/bin/ASTRID-patched", "-i", g, "-o", f"{d}/m.astrid2p.tre"],
        "ape": ["Rscript", f"{HERE}/ape_methods.R", f"{d}/m.D.csv", f"{d}/m.N.csv", f"{d}/m"],
    }


def main():
    os.nice(19)
    rows = json.load(open(RES)) if os.path.exists(RES) else []
    done = {(r["ngenes"], r["run"], r["method"]) for r in rows}
    for ng in NGS:
        for rep in REPS:
            for ils in ("10M", "500K"):
                for cond in CONDS:
                    run = f"{ils}_{rep}_est_{cond}"
                    src = f"{HERE}/data/full/njm_g{ng}/{run}"
                    d = f"{OUT}/{ng}_{run}"
                    os.makedirs(d, exist_ok=True)
                    for f in ("genes.tre", "m.D.csv", "m.N.csv"):
                        shutil.copy(f"{src}/{f}", f"{d}/{f}")
                    for m, c in cmds(d).items():
                        if (ng, run, m) in done:
                            continue
                        while os.getloadavg()[0] > MAX_LOAD:
                            time.sleep(60)
                        l0 = os.getloadavg()[0]
                        t = time.perf_counter()
                        r = subprocess.run(["taskset", "-c", CORE] + c, capture_output=True, text=True)
                        s = time.perf_counter() - t
                        row = {"ngenes": ng, "run": run, "ils": ils, "rep": rep, "cond": cond, "method": m,
                               "secs": round(s, 3), "ok": r.returncode == 0, "load_start": round(l0, 2),
                               "load_end": round(os.getloadavg()[0], 2)}
                        rows.append(row)
                        json.dump(rows, open(RES, "w"), indent=1)
                        print(json.dumps(row), flush=True)


if __name__ == "__main__":
    main()
