"""Clean re-timing of CAST stage 1 on 1000-taxon NJMerge pattern datasets (2026-12-01), companion to retime1000.py.

Run pinned to one idle core with one thread, datasets one after another:
  taskset -c 11 nice -n 5 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
      python retime_stage1.py DS [DS ...]  ->  results/full/retime_stage1.jsonl
Times the matrix (fast_D), the calibrated fill, the shortest-path fill and FastME on each fill, as run_cast in
njm1000_pilot.py. Outputs go to data/full/njm1000/<DS>/retime/s1.*; the pattern-run files are not touched.
"""
import json, os, sys, time
sys.argv_saved = sys.argv[:]
sys.argv = [sys.argv[0], "/nonexistent", "1"]  # njm1000_pilot parses argv at import
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
from njm1000_pilot import fast_D, cast, tf  # noqa: E402

OUT = f"{HERE}/results/full/retime_stage1.jsonl"
BASE = f"{HERE}/data/full/njm1000"

for ds in sys.argv_saved[1:]:
    d = f"{BASE}/{ds}"
    os.makedirs(f"{d}/retime", exist_ok=True)
    taxa = open(f"{d}/m.D.csv").readline().strip().split(",")[1:]
    secs = {}
    t = time.time(); D, _ = fast_D(f"{d}/genes.tre", taxa); secs["matrix"] = time.time() - t
    ref = np.load(f"{d}/m.D.npy")
    same = bool(np.allclose(np.nan_to_num(D, nan=-1), np.nan_to_num(ref, nan=-1)))
    pre = f"{d}/retime/s1"
    t = time.time(); Fc = cast.cal_fill(D, taxa, f"{pre}.cal"); secs["fill_cal"] = time.time() - t
    t = time.time(); Fs = cast.sp_fill(D); secs["fill_sp"] = time.time() - t
    t = time.time(); oc = tf.fastme(Fc, taxa, f"{pre}.cal"); secs["fastme_cal"] = time.time() - t
    t = time.time(); os_ = tf.fastme(Fs, taxa, f"{pre}.sp"); secs["fastme_sp"] = time.time() - t
    row = {"ds": ds, "same_D": same, "ok": bool(oc and os_), "secs": {k: round(v, 2) for k, v in secs.items()},
           "stage1_secs": round(sum(secs.values()), 2)}
    with open(OUT, "a") as f:
        f.write(json.dumps(row) + "\n")
    print(json.dumps(row), flush=True)
open(f"{HERE}/retime_stage1.done", "w").write(time.ctime() + "\n")
