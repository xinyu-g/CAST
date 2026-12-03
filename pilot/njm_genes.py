"""Number of genes: the NJMerge study-combination comparison with 500 and 1000 gene trees per replicate (2026-11-21).

Same datasets and pruning as njm.py (101 taxa, heights 10M / 500K, reps 1-10, estimated
FastTree exon trees or true gene trees, conditions full / u2 / c2 / c4 / c8, same seeds), with the first NG gene
trees instead of 200. Methods are those of the proposal's Table 2:
  njs                  ape NJ* (pilot.distance_methods also returns BioNJ* and MVR*)
  astrid2p             ASTRID-2 with the bug fix (patches/astrid2-build-and-fill-in.patch), native Linux build
  spfill, calfill,     cast.py (two-start CAST, the current definition): ASTRID-SP and ASTRID-Cal stage-1 trees,
  cast_sp, cast_cal,   Asteroid -t from each, and CAST = the start with the better Asteroid score. Note: the 200-gene
  cast                 table's calibrated fill came from njm_v2.py (two calibrated rounds); cast.py fits once.
  astral               ASTRAL-III 5.7.8
  astral4              ASTRAL-IV (ASTER 1.23, one thread)
  asteroid             Asteroid v1.0, -r 10 random starts
  asteroid_r0          Asteroid v1.0, -r 0 (its own ASTRID start)
Scores: nRF, nQD and within/between-group edges (metrics.score) plus nFN/nFP.

Shared machines: the process runs at nice 19, every tool runs with one thread, and a worker starts a job only when
the 1-minute load average leaves at least MIN_IDLE cores idle (checked every 60 s), so the sweep fills idle cores
and backs off when other users' jobs need them.

  python njm_genes.py NG [workers] [kinds] [conds]  ->  data/full/njm_g<NG>/<run>/row.json, results/full/njm_g<NG>.json
"""
import json, os, random, subprocess, sys, time
from multiprocessing import Pool
NG = int(sys.argv[1])
WORKERS = int(sys.argv[2]) if len(sys.argv) > 2 else 4
KINDS = sys.argv[3].split(",") if len(sys.argv) > 3 else ["est", "true"]
CONDS = sys.argv[4].split(",") if len(sys.argv) > 4 else ["full", "u2", "c2", "c4", "c8"]
MIN_IDLE = int(os.environ.get("MIN_IDLE", "2"))
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.environ.get("NJM_SRC", os.path.realpath(f"{HERE}/../downloads/simdata/njmerge_full"))
sys.argv = [sys.argv[0], SRC, "10", "est"]  # njm / onekp parse argv at import
sys.path.insert(0, HERE)
import numpy as np
import njm, onekp, grid, metrics, pilot

njm.NGENES = NG
OUT = f"{HERE}/data/full/njm_g{NG}"
RES = f"{HERE}/results/full/njm_g{NG}.json"
ASTEROID = f"{HERE}/bin/asteroid_v1.0_start"
ASTRID_P = f"{HERE}/bin/ASTRID-patched"
ASTRAL4 = os.path.join(os.path.dirname(sys.executable), "astral4")
NCPU = os.cpu_count()


def wait_for_core():
    while os.getloadavg()[0] > NCPU - MIN_IDLE:
        time.sleep(60)


def timed(cmd):
    t = time.time()
    r = subprocess.run(cmd, capture_output=True, text=True)
    return time.time() - t, r


def run_one(job):
    ils, rep, kind, cond = job
    d = f"{OUT}/{ils}_{rep}_{kind}_{cond}"
    if os.path.exists(f"{d}/row.json"):
        return json.load(open(f"{d}/row.json"))
    wait_for_core()
    os.makedirs(d, exist_ok=True)
    st, gts, taxa = njm.load(ils, rep, kind)
    assert len(gts) == NG, (len(gts), NG)
    sfile = f"{d}/species.tre"
    open(sfile, "w").write(onekp.clean(st) + "\n")
    gene_taxa = [{l.taxon.label for l in t.leaf_node_iter()} for t in gts]
    c = 2 if cond == "full" else int(cond[1:])
    groups = grid.cut_groups(st, c)
    base = {"ils": ils, "rep": rep, "gt": kind, "cond": cond, "ngenes": NG}
    try:
        sp, sizes = onekp.presence(st, gene_taxa, c, random.Random(f"njm-{ils}-{rep}-{kind}-c{c}"))
    except onekp.TooFewGroups as e:
        if cond != "full":
            row = base | {"excluded": str(e)}
            json.dump(row, open(f"{d}/row.json", "w"), indent=1)
            return row
        sp, groups = None, None
    if cond == "full":
        pres, sizes = dict(enumerate(gene_taxa)), None
    elif cond.startswith("c"):
        pres = sp
    else:
        pres, sizes = onekp.uniform(gene_taxa, onekp.pairs(sp), random.Random(f"njm-{ils}-{rep}-{kind}-u{c}")), None
    gf = f"{d}/genes.tre"
    onekp.write_genes(gts, pres, gf)
    D, N = onekp.matrix(gf, taxa)
    off = ~np.eye(len(taxa), dtype=bool)
    row = base | {"groups": sizes, "genes_used": sum(len(s) >= 4 for s in pres.values()),
                  "missing_frac": round(float(np.isnan(D[off]).mean()), 3), "secs": {}, "fail": {}}
    pre = f"{d}/m"
    trees = {}
    t = time.time()
    for m, f in pilot.distance_methods(D, N, taxa, pre).items():
        trees[m] = f
    row["secs"]["ape_all"] = round(time.time() - t, 2)
    s, r = timed([ASTRID_P, "-i", gf, "-o", f"{pre}.astrid2p.tre"])
    trees["astrid2p"], row["secs"]["astrid2p"] = f"{pre}.astrid2p.tre", round(s, 2)
    s, r = timed([sys.executable, f"{HERE}/cast.py", gf, f"{pre}"])
    row["secs"]["cast_total"] = round(s, 2)
    if r.returncode:
        row["fail"]["cast"] = (r.stderr or r.stdout)[-300:]
    trees |= {"spfill": f"{pre}.sp.tre", "calfill": f"{pre}.cal.tre", "cast_sp": f"{pre}.cast_sp.bestTree.newick",
              "cast_cal": f"{pre}.cast_cal.bestTree.newick", "cast": f"{pre}.cast.tre"}
    t = time.time()
    trees["astral"] = pilot.run_astral(gf, pre)
    row["secs"]["astral"] = round(time.time() - t, 2)
    s, r = timed([ASTRAL4, "-t", "1", "-i", gf, "-o", f"{pre}.astral4.tre"])
    trees["astral4"], row["secs"]["astral4"] = f"{pre}.astral4.tre", round(s, 2)
    s, r = timed([ASTEROID, "-i", gf, "-p", f"{pre}.asteroid", "-r", "10"])
    trees["asteroid"], row["secs"]["asteroid"] = f"{pre}.asteroid.bestTree.newick", round(s, 2)
    s, r = timed([ASTEROID, "-i", gf, "-p", f"{pre}.ast_r0", "-r", "0"])
    trees["asteroid_r0"], row["secs"]["asteroid_r0"] = f"{pre}.ast_r0.bestTree.newick", round(s, 2)
    row["score"] = {}
    for m, f in trees.items():
        sc = metrics.score(f, sfile, taxa, groups)
        row["score"][m] = sc if sc == "FAIL" else sc | metrics.fn_fp(f, sfile, taxa)
    json.dump(row, open(f"{d}/row.json", "w"), indent=1)
    print(json.dumps(base | {"nRF": {m: (v if v == "FAIL" else v["nRF"]) for m, v in row["score"].items()}}),
          flush=True)
    return row


def main():
    os.nice(19)
    jobs = [(ils, rep, kind, cond) for rep in range(1, 11) for ils in ("10M", "500K")
            for kind in KINDS for cond in CONDS]
    with Pool(WORKERS) as pool:
        rows = pool.map(run_one, jobs, chunksize=1)
    os.makedirs(os.path.dirname(RES), exist_ok=True)
    json.dump(rows, open(RES, "w"), indent=1)


if __name__ == "__main__":
    main()
