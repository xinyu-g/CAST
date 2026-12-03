"""Run ASTRID-2 with the bug fix, with and without --calibrate, on the dev datasets."""
import glob, json, os, subprocess, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid, test_bridge as tb

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = "bin/ASTRID-calib-linux-arm64"

def run(gt, out, extra):
    rel = lambda p: os.path.relpath(p, HERE)
    r = subprocess.run(["docker", "run", "--rm", "--platform", "linux/arm64", "-v", f"{os.path.realpath(HERE)}:/w",
                        "-w", "/w", "ubuntu:20.04", f"/w/{BIN}", "-i", rel(gt), "-o", rel(out)] + extra,
                       capture_output=True, text=True)
    return out if r.returncode == 0 and os.path.exists(out) else None

def one(path):
    r = json.load(open(path))
    base = f"{HERE}/data/{r['ils']}_{r['rep']}/{r['cond']}/{r['gt']}"
    sfile = grid.species_tree_file(r["ils"], r["rep"])
    sc = lambda f: tb.score(sfile, f)["nRF"] if f else "FAIL"
    return {k: r[k] for k in ("ils", "rep", "cond", "gt", "density")} | {
        "astral": r["score"]["astral"]["nRF"], "astrid2p": r["score"]["astrid2p"]["nRF"],
        "nocal": sc(run(f"{base}.tre", f"{base}.astrid2c0.tre", [])),
        "cal": sc(run(f"{base}.tre", f"{base}.astrid2cal.tre", ["--calibrate"]))}

if __name__ == "__main__":
    reps = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    paths = [p for p in sorted(glob.glob(f"{HERE}/results/grid/*.json"))
             if json.load(open(p))["rep"] <= reps and "uniform40" not in p]
    with Pool(6) as pool:
        rows = pool.map(one, paths)
    json.dump(rows, open(f"{HERE}/results/calib_dev.json", "w"), indent=1)
