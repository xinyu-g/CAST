"""Hybrid: start Asteroid's search (unbiased induced-length objective) from a calibrated fill-in tree.

bin/asteroid_v1.0_start is Asteroid 1.0 built from source with a --starting-tree option
(patches/asteroid-starting-tree.patch); without -t it behaves exactly like the unpatched source.

  python hybrid_asteroid.py dev    development replicates 1-3 (study-combination conditions)
  python hybrid_asteroid.py eval   evaluation replicates 4-13 (all conditions except locus overlap)
  python hybrid_asteroid.py overlap   evaluation replicates 4-13, locus-overlap conditions only
"""
import glob, json, os, subprocess, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid, test_bridge as tb

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = f"{HERE}/bin/asteroid_v1.0_start"

def starts(base, kind):
    """Starting trees: calibrated ASTRID-2 and calibrated fill + FastME (grid on eval, corrected.py on dev)."""
    cal = f"{base}/{kind}.astrid2cal.tre"
    fill = f"{base}/{kind}.calfill.fillfme.tre"
    if not os.path.exists(fill):
        fill = f"{base}/corr_{kind}/U.fillfme.tre"
    return {"cal": cal, "calfill": fill}

def run_one(path):
    r = json.load(open(path))
    base = f"{HERE}/data/{r['ils']}_{r['rep']}/{r['cond']}"
    pre = f"{base}/{r['gt']}"
    sfile = grid.species_tree_file(r["ils"], r["rep"])
    sc = lambda f: tb.score(sfile, f)["nRF"] if os.path.exists(f) and os.path.getsize(f) > 0 else "FAIL"
    row = {k: r[k] for k in ("ils", "rep", "cond", "gt", "density")}
    row["astral"] = r["score"]["astral"]["nRF"]
    jobs = {"ast_r30": ["-r", "30"]}
    for name, f in starts(base, r["gt"]).items():
        row[f"start_{name}"] = sc(f)
        if os.path.exists(f):
            jobs[f"ast_from_{name}"] = ["-t", f]
    for name, extra in jobs.items():
        prefix = f"{pre}.{name}"
        subprocess.run([BIN, "-i", f"{pre}.tre", "-p", prefix] + extra, capture_output=True)
        row[name] = sc(prefix + ".bestTree.newick")
    return row

def main():
    which = sys.argv[1]
    paths = sorted(glob.glob(f"{HERE}/results/grid/*.json"))
    keep = (lambda r: r["rep"] <= 3) if which == "dev" else (lambda r: r["rep"] >= 4)
    paths = [p for p in paths if keep(json.load(open(p)))]
    if which == "dev":
        paths = [p for p in paths if os.path.basename(p).split("_")[2].startswith("c")]
    is_overlap = lambda p: "_o0" in os.path.basename(p)
    paths = [p for p in paths if is_overlap(p) == (which == "overlap")]
    with Pool(8) as pool:
        rows = pool.map(run_one, paths)
    json.dump(rows, open(f"{HERE}/results/hybrid_asteroid_{which}.json", "w"), indent=1)

if __name__ == "__main__":
    main()
