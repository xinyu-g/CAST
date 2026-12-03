"""Clean re-timing of CAST stage 2 and ASTRAL-III on 1000-taxon NJMerge pattern datasets (2026-12-01).

The pattern runs of njm1000_pilot.py timed CAST as wall time including waits for the Asteroid memory guard (two slots
shared by all workers), so their CAST times are not comparable with ASTRAL-III. Here every run is one process pinned to
one idle core (taskset) with one thread, and its time is the elapsed time of that process alone (GNU time -v), so
waiting for memory before the start is not counted. Jobs: for each dataset, Asteroid from the Cal-tree and from the
SP-tree (the two searches of CAST, start trees m.cal.tre and m.sp.tre from the pattern run) and ASTRAL-III.
Before an Asteroid start the job waits until MemAvailable exceeds the njm1000_pilot estimate plus 40 GB (lock held
180 s after a start so the next start sees its memory); that wait is recorded separately and not part of the time.

  CORES=3,7,9,11,19,21 python retime1000.py DS [DS ...]  ->  results/full/retime1000.jsonl (finished jobs skipped)
Outputs in data/full/njm1000/<DS>/retime/.
"""
import fcntl, json, os, re, subprocess, sys, time
from multiprocessing import Pool, current_process
sys.argv_saved = sys.argv[:]
sys.argv = [sys.argv[0], "/nonexistent", "1"]  # njm1000_pilot parses argv at import
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from njm1000_pilot import ASTEROID, ASTRAL_JAR, asteroid_mem_gb, mem_available_gb  # noqa: E402

CORES = [int(c) for c in os.environ.get("CORES", "3,7,9,11,19,21").split(",")]
OUT = f"{HERE}/results/full/retime1000.jsonl"
BASE = f"{HERE}/data/full/njm1000"
LOCK = f"{BASE}/.retime_mem"


def gnu_time(stderr):
    el = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): ([\d:.]+)", stderr)
    rss = re.search(r"Maximum resident set size \(kbytes\): (\d+)", stderr)
    usr = re.search(r"User time \(seconds\): ([\d.]+)", stderr)
    secs = None
    if el:
        parts = [float(x) for x in el.group(1).split(":")]
        secs = sum(p * 60 ** i for i, p in enumerate(reversed(parts)))
    return secs, (int(rss.group(1)) / 1e6 if rss else None), (float(usr.group(1)) if usr else None)


def job(spec):
    ds, kind = spec
    core = CORES[(current_process()._identity[0] - 1) % len(CORES)]
    d = f"{BASE}/{ds}"
    os.makedirs(f"{d}/retime", exist_ok=True)
    genes = f"{d}/genes.tre"
    waited = 0.0
    if kind == "astral":
        cmd = ["java", "-Xmx16g", "-jar", ASTRAL_JAR, "-i", genes, "-o", f"{d}/retime/astral.tre"]
        lockf = None
    else:
        start = f"{d}/m.{kind}.tre"
        cmd = [ASTEROID, "-i", genes, "-p", f"{d}/retime/{kind}", "-t", start]
        need = min(asteroid_mem_gb(genes), 400.0)
        lockf = open(LOCK, "w")
        fcntl.flock(lockf, fcntl.LOCK_EX)
        t = time.time()
        while mem_available_gb() < need + 40:
            time.sleep(60)
        waited = time.time() - t
    p = subprocess.Popen(["taskset", "-c", str(core), "nice", "-n", "5", "/usr/bin/time", "-v"] + cmd,
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                         env=dict(os.environ, OMP_NUM_THREADS="1"))
    if lockf:
        try:
            p.wait(timeout=180)
        except subprocess.TimeoutExpired:
            pass
        fcntl.flock(lockf, fcntl.LOCK_UN)
        lockf.close()
    out, err = p.communicate()
    secs, gb, usr = gnu_time(err)
    row = {"ds": ds, "kind": kind, "core": core, "rc": p.returncode, "secs": secs, "user_secs": usr, "mem_gb": gb,
           "waited_secs": round(waited)}
    if kind != "astral" and p.returncode == 0:
        try:
            row["score"] = float(open(f"{d}/retime/{kind}.scores.txt").read().split()[0])
        except Exception:
            pass
    return row


if __name__ == "__main__":
    dsets = sys.argv_saved[1:]
    done = set()
    if os.path.exists(OUT):
        done = {(r["ds"], r["kind"]) for r in map(json.loads, open(OUT)) if r.get("rc") == 0}
    jobs = [(ds, k) for ds in dsets for k in ("cal", "sp", "astral") if (ds, k) not in done]
    print(len(jobs), "jobs on cores", CORES, flush=True)
    with Pool(len(CORES)) as pool, open(OUT, "a") as f:
        for row in pool.imap_unordered(job, jobs):
            f.write(json.dumps(row) + "\n")
            f.flush()
            print(json.dumps(row), flush=True)
    open(f"{HERE}/retime1000.done", "w").write(time.ctime() + "\n")
