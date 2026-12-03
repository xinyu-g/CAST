"""Fragmentary-taxa missingness (2026-11-08): the pattern seen within orders of the Upham et al. mammal matrix,
where missing pairs almost always involve a species sequenced at one or two loci.

A fraction f of the taxa, chosen uniformly at random, are fragmentary: each is present in M = 5 random genes
(2.5% of 200). Every other taxon is present in each gene with probability 1 - DROPOUT (0.9). Two fragmentary
taxa rarely share a gene, so missing pairs are pairs of fragmentary taxa, which are not related to the tree.
Conditions f25, f50, f75 on the NJMerge data (both heights, reps 1-10, true and estimated gene trees, first 200
genes), with the fixed matrix.

Methods (nRF, nQD, nFN/nFP against the true species tree):
  astral    ASTRAL-III 5.7.8                    asteroid  Asteroid v1.0, 10 random starts
  njs       NJ* (ape)                           calfill   calibrated fill + FastME
  spfill    shortest-path fill + FastME         cast_cal  Asteroid -t from calfill
  cast_sp   Asteroid -t from spfill             cast      CAST: cast_cal or cast_sp, whichever has the better Asteroid score

  python njm_fragmentary.py <NJMerge dir containing gene-trees/> [workers]   ->  results/full/njm_fragmentary.json
"""
import json, os, random, subprocess, sys, time
from multiprocessing import Pool
import numpy as np
NJM_DIR = sys.argv[1]
WORKERS = int(sys.argv[2]) if len(sys.argv) > 2 else 4
sys.argv = [sys.argv[0], NJM_DIR, "10", "est,true"]  # njm and onekp parse argv at import
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import njm, onekp, pilot, metrics, mas, corrected as co

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = f"{HERE}/data/full/njm_frag"
ASTEROID = f"{HERE}/bin/asteroid_v1.0_start"
M = 5


def frag_presence(taxa, gene_taxa, f, rng):
    frag = set(rng.sample(taxa, round(f * len(taxa))))
    pres = {g: {t for t in sorted(gt) if t not in frag and rng.random() >= pilot.DROPOUT} for g, gt in enumerate(gene_taxa)}
    for t in sorted(frag):
        for g in rng.sample(range(len(gene_taxa)), M):
            if t in gene_taxa[g]:
                pres[g].add(t)
    return pres, sorted(frag)


def score_file(f):
    try:
        return float(open(f).read().split()[0])
    except (OSError, ValueError, IndexError):
        return None


def run_one(job):
    ils, rep, kind, f = job
    d = f"{OUT}/{ils}_{rep}_{kind}_f{round(100 * f)}"
    if os.path.exists(f"{d}/row.json"):
        return json.load(open(f"{d}/row.json"))
    os.makedirs(d, exist_ok=True)
    st, gts, taxa = njm.load(ils, rep, kind)
    sfile = f"{d}/species.tre"
    open(sfile, "w").write(onekp.clean(st) + "\n")
    gene_taxa = [{l.taxon.label for l in t.leaf_node_iter()} for t in gts]
    pres, frag = frag_presence(taxa, gene_taxa, f, random.Random(f"njm-frag-{ils}-{rep}-{kind}-{f}"))
    gf = f"{d}/genes.tre"
    onekp.write_genes(gts, pres, gf)
    D, N = onekp.matrix(gf, taxa)
    off = ~np.eye(len(taxa), dtype=bool)
    co.write_csv(f"{d}/m.D.csv", D, taxa)
    row = {"ils": ils, "rep": rep, "gt": kind, "cond": f"f{round(100 * f)}", "fragmentary": len(frag),
           "genes_used": sum(len(s) >= 4 for s in pres.values()),
           "missing_frac": round(float(np.isnan(D[off]).mean()), 3), "trees": {}, "secs": {}, "asteroid_score": {}}
    t = time.time()
    row["trees"]["njs"] = pilot.distance_methods(D, N, taxa, f"{d}/m").get("njs")
    row["secs"]["njs"] = round(time.time() - t, 2)
    t = time.time()
    subprocess.run(f"{pilot.ASTRAL3} -i {gf} -o {d}/m.astral.tre 2> {d}/m.astral.log", shell=True)
    row["trees"]["astral"], row["secs"]["astral"] = f"{d}/m.astral.tre", round(time.time() - t, 2)
    t = time.time()
    subprocess.run([ASTEROID, "-i", gf, "-p", f"{d}/m.asteroid", "-r", "10"], capture_output=True)
    row["trees"]["asteroid"], row["secs"]["asteroid"] = f"{d}/m.asteroid.bestTree.newick", round(time.time() - t, 2)
    t = time.time()
    row["trees"]["calfill"] = co.astrid_py(D, taxa, f"{d}/m.calpy")
    row["secs"]["calfill"] = round(time.time() - t, 2)
    t = time.time()
    row["trees"]["spfill"], row["spfill_info"] = mas.spfill(D, taxa, f"{d}/m.spfill")
    row["secs"]["spfill"] = round(time.time() - t, 2)
    for m, start in (("cast_cal", "calfill"), ("cast_sp", "spfill")):
        if not metrics.ok(row["trees"][start]):
            row["trees"][m] = None
            continue
        t = time.time()
        subprocess.run([ASTEROID, "-i", gf, "-p", f"{d}/m.{m}", "-t", row["trees"][start]], capture_output=True)
        row["trees"][m], row["secs"][m] = f"{d}/m.{m}.bestTree.newick", round(time.time() - t, 2)
        row["asteroid_score"][m] = score_file(f"{d}/m.{m}.scores.txt")
    sc = {m: s for m, s in row["asteroid_score"].items() if s is not None}
    if sc:
        row["cast_pick"] = max(sc, key=sc.get)  # Asteroid scores: higher is better
        row["trees"]["cast"] = row["trees"][row["cast_pick"]]
    row["score"] = {}
    for m, tf_ in row["trees"].items():
        s = metrics.score(tf_, sfile, taxa)
        row["score"][m] = s if s == "FAIL" else s | metrics.fn_fp(tf_, sfile, taxa)
    json.dump(row, open(f"{d}/row.json", "w"), indent=1)
    print(json.dumps({"run": os.path.basename(d), "missing": row["missing_frac"], "pick": row.get("cast_pick"),
                      "nRF": {m: (v if v == "FAIL" else v["nRF"]) for m, v in row["score"].items()}}), flush=True)
    return row


def main():
    jobs = [(ils, rep, kind, f) for ils in ("10M", "500K") for rep in range(1, 11)
            for kind in ("est", "true") for f in (0.25, 0.5, 0.75)]
    only = os.environ.get("FR_ONLY")
    if only:
        jobs = [j for j in jobs if f"{j[0]}_{j[1]}_{j[2]}_f{round(100 * j[3])}" in only.split(",")]
    print(len(jobs), "datasets", flush=True)
    with Pool(WORKERS) as pool:
        rows = pool.map(run_one, jobs)
    if not only:
        json.dump(rows, open(f"{HERE}/results/full/njm_fragmentary.json", "w"), indent=1)


if __name__ == "__main__":
    main()
