"""Clade-based deletion with outgroups or a backbone (2026-11-09): the fourth missingness pattern of the proposal.

Gene taxon sets come from njm_clade_calib.presence (clade genes as in Nute et al. 2018, no complete genes):
  B   20% backbone genes (2 taxa from each of the 8 groups of grid.cut_groups at c = 8), 80% clade genes
  O   clade genes, each with 2 random taxa from the sister clade of its chosen clade (lowest level only)
  OB  both
Clade-size caps per level (from njm_clade_calib.py): B 0.92 / 0.45 / 0.3, OB 0.8 / 0.3 / 0.2, O 0.8, leaving
about 37%, 68% and 77% of the entries missing. Each draw is applied on top of the taxa of each gene tree; a draw whose
graph of observed pairs is disconnected is redrawn. Taxa that appear in no gene are removed from the matrix and the true
species tree before scoring. NJMerge data, both heights, reps 1-10, true and estimated gene trees, first 200 genes.

Methods (nRF, nQD, nFN/nFP against the pruned true species tree):
  astral      ASTRAL-III 5.7.8                    asteroid    Asteroid v1.0, 10 random starts
  njs         NJ* (ape)                           astrid_sp   shortest-path fill + FastME
  astrid_cal  one-round calibrated fill + FastME  cast_sp / cast_cal  Asteroid -t from each
  cast        cast_sp or cast_cal, whichever has the better Asteroid score

  python njm_clade.py <NJMerge dir containing gene-trees/> [workers]   ->  results/full/njm_clade.json
"""
import json, os, random, subprocess, sys, time
from multiprocessing import Pool
import numpy as np
NJM_DIR = sys.argv[1]
WORKERS = int(sys.argv[2]) if len(sys.argv) > 2 else 4
sys.argv = [sys.argv[0], NJM_DIR, "10", "est,true"]  # njm and onekp parse argv at import
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import njm, onekp, pilot, metrics, mas, corrected as co, tree_free as tf, njm_clade_calib as cc

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = f"{HERE}/data/full/njm_clade"
ASTEROID = f"{HERE}/bin/asteroid_v1.0_start"
SETTINGS = [("B", 1, 0.92), ("B", 2, 0.45), ("B", 3, 0.3), ("OB", 1, 0.8), ("OB", 2, 0.3), ("OB", 3, 0.2), ("O", 1, 0.8)]
MAX_DRAWS = 20


def score_file(f):
    try:
        return float(open(f).read().split()[0])
    except (OSError, ValueError, IndexError):
        return None


def astrid_cal1(D, taxa, pre):
    """ASTRID-Cal with one round: UPGMA*, calibrated fill, FastME with NNI and SPR (as in cal_oneround.py)."""
    up = f"{pre}.upgma.tre"
    open(up, "w").write(co.upgma_star(D, taxa) + "\n")
    F = np.where(np.isnan(D), co.calibrated_fill(D, co.internode(up, taxa)), D)
    np.fill_diagonal(F, 0)
    return tf.fastme(F, taxa, pre)


def draw(st, gene_taxa, variant, cap, seed):
    for k in range(MAX_DRAWS):
        _, sets = cc.presence(st, variant, cap, random.Random(f"{seed}-{k}"))
        pres = {g: S & gene_taxa[g] for g, S in enumerate(sets)}
        present = sorted(set().union(*(S for S in pres.values() if len(S) >= 4)))
        miss, comps, _ = cc.measure(present, [pres[g] for g in pres])
        if comps == 1:
            return pres, present, k + 1
    return pres, present, None


def run_one(job):
    ils, rep, kind, variant, level, cap = job
    d = f"{OUT}/{ils}_{rep}_{kind}_{variant}{level}"
    if os.path.exists(f"{d}/row.json"):
        return json.load(open(f"{d}/row.json"))
    os.makedirs(d, exist_ok=True)
    st, gts, all_taxa = njm.load(ils, rep, kind)
    gene_taxa = [{l.taxon.label for l in t.leaf_node_iter()} for t in gts]
    pres, taxa, draws = draw(st, gene_taxa, variant, cap, f"njm-clade-{ils}-{rep}-{kind}-{variant}{level}")
    absent = sorted(set(all_taxa) - set(taxa))
    pres = {g: S & set(taxa) for g, S in pres.items()}
    st.prune_taxa_with_labels(absent)
    sfile = f"{d}/species.tre"
    open(sfile, "w").write(onekp.clean(st) + "\n")
    gf = f"{d}/genes.tre"
    onekp.write_genes(gts, pres, gf)
    D, N = onekp.matrix(gf, taxa)
    off = ~np.eye(len(taxa), dtype=bool)
    co.write_csv(f"{d}/m.D.csv", D, taxa)
    row = {"ils": ils, "rep": rep, "gt": kind, "variant": variant, "level": level, "cap": cap, "draws": draws,
           "absent": absent, "genes_used": sum(len(s) >= 4 for s in pres.values()),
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
    row["trees"]["astrid_cal"] = astrid_cal1(D, taxa, f"{d}/m.cal1")
    row["secs"]["astrid_cal"] = round(time.time() - t, 2)
    t = time.time()
    row["trees"]["astrid_sp"], row["spfill_info"] = mas.spfill(D, taxa, f"{d}/m.spfill")
    row["secs"]["astrid_sp"] = round(time.time() - t, 2)
    for m, start in (("cast_cal", "astrid_cal"), ("cast_sp", "astrid_sp")):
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
    print(json.dumps({"run": os.path.basename(d), "missing": row["missing_frac"], "absent": len(absent),
                      "draws": draws, "pick": row.get("cast_pick"),
                      "nRF": {m: (v if v == "FAIL" else v["nRF"]) for m, v in row["score"].items()}}), flush=True)
    return row


def main():
    jobs = [(ils, rep, kind, v, lev, cap) for ils in ("10M", "500K") for rep in range(1, 11)
            for kind in ("est", "true") for v, lev, cap in SETTINGS]
    only = os.environ.get("CL_ONLY")
    if only:
        jobs = [j for j in jobs if f"{j[0]}_{j[1]}_{j[2]}_{j[3]}{j[4]}" in only.split(",")]
    print(len(jobs), "datasets", flush=True)
    with Pool(WORKERS) as pool:
        rows = pool.map(run_one, jobs)
    if not only:
        json.dump(rows, open(f"{HERE}/results/full/njm_clade.json", "w"), indent=1)


if __name__ == "__main__":
    main()
