"""Step 5 extra methods on every finished run directory of the full experiments.

  sdm_mvrs, sdm_bionjs  SDM consensus of the per-study matrices, then MVR* / BioNJ* (study-combination runs only)
  add_fme               four-point completion (ape::additive), then FastME with NNI and SPR
  mvrs_d2, mvrs_emp     MVR* with variance D^2/N and with the empirical gene-tree variance / N
  tqmc                  TREE-QMC on the gene trees (default normalization)
  q_full, q_part        the quartet method on the matrix (full quartets; plus partial quartets), wQMC in Docker
The R part is baselines2.py's script. Results go to extra.json next to each row.json and are collected in
results/full/extras_<dataset>.json; 1KP is scored against each method's own tree on the full data, as in onekp.py.

  python extras.py njm|nute <data dir>     (the directory passed to njm.py / nute.py)
  python extras.py onekp <data dir>
  python extras.py simphy <reps, e.g. 4-13>
"""
import json, os, random, subprocess, sys, time
if len(sys.argv) > 2:  # pool workers are spawned with the rewritten argv and read the dataset from the environment
    os.environ["EXTRAS_DATASET"] = sys.argv[1]
    sys.argv = [sys.argv[0]] + sys.argv[2:]
DATASET = os.environ["EXTRAS_DATASET"]
from multiprocessing import Pool
import numpy as np
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid, metrics, pilot, qmethod as qm, corrected as co, baselines2 as b2
if DATASET in ("njm", "nute"):
    import njm, onekp
    if DATASET == "nute":
        import nute  # sets njm.OUT, njm.load and njm.FILES for the Nute data
    OUT = njm.OUT
elif DATASET == "onekp":
    import onekp
    OUT = onekp.OUT
else:
    import onekp, simphy_full as sf
    OUT = sf.OUT

HERE = os.path.dirname(os.path.abspath(__file__))
TOL, PW = 0.25, 1.0  # the pilot's locked partial-quartet parameters (grid.py --tol/--pw)
NAMES = ("sdm_mvrs", "sdm_bionjs", "add_fme", "mvrs_d2", "mvrs_emp")
R_TIMEOUT = 300  # seconds; the slowest finished run took 3.5

def read_taxa(d):
    return open(f"{d}/m.D.csv").readline().strip().split(",")[1:]

def read_csv(path):
    return np.array([[np.nan if x == "NA" else float(x) for x in l.strip().split(",")[1:]] for l in list(open(path))[1:]])

def study_labels(d, row):
    """Study of each line of genes.tre, or None outside the study-combination conditions."""
    cond = row["cond"]
    if not cond.startswith("c"):
        return None
    labels = {}
    if DATASET == "simphy":  # grid.presence: genes 0..39 are the backbone, the rest cycle through the clade studies
        pres = json.load(open(f"{sf.OUT}/presence/{row['ils']}_{row['rep']}_{cond}.json"))
        k = len(grid.cut_groups(sf.species(row["ils"], row["rep"]), int(cond[1])))
        kept = sorted(int(g) for g, s in pres.items() if len(s) >= 4)
        sets = [sorted(pres[str(g)]) for g in kept]
        labels = {g: "backbone" if g < pilot.BACKBONE_GENES else f"study{(g - pilot.BACKBONE_GENES) % k}" for g in kept}
    elif DATASET == "onekp":
        gts, refs, taxa, rename = onekp.load()
        stree = onekp.rooted_reference(refs["ref"], rename)
        gene_taxa = [{l.taxon.label for l in t.leaf_node_iter()} for t in gts]
        pres, _ = onekp.presence(stree, gene_taxa, int(cond[1:]), random.Random(f"onekp-{cond}-{row['rep']}"), labels)
        kept = sorted(g for g, s in pres.items() if len(s) >= 4)
        sets = [sorted(pres[g]) for g in kept]
    else:
        st, gts, taxa = njm.load(row["ils"], row["rep"], row["gt"])
        gene_taxa = [{l.taxon.label for l in t.leaf_node_iter()} for t in gts]
        c = int(cond[1:])
        pres, _ = onekp.presence(st, gene_taxa, c, random.Random(f"njm-{row['ils']}-{row['rep']}-{row['gt']}-c{c}"), labels)
        kept = sorted(g for g, s in pres.items() if len(s) >= 4)
        sets = [sorted(pres[g]) for g in kept]
    got = [sorted(x.taxon.label for x in dendropy.Tree.get(data=l, schema="newick", preserve_underscores=True).leaf_node_iter())
           for l in open(f"{d}/genes.tre") if l.strip()]
    assert got == sets, f"{d}: regenerated presence does not match genes.tre"
    return [labels[g] for g in kept]

def r_methods(d, taxa, labels):
    """SDM, four-point completion and the MVR* variance variants (baselines2.R) on the run's gene trees."""
    out = f"{d}/x"
    G, P = co.gene_matrices(f"{d}/genes.tre", taxa)
    D = co.average(G)
    N = (~np.isnan(G)).sum(axis=0).astype(float)
    with np.errstate(invalid="ignore", divide="ignore"):
        V2 = np.where(N > 0, D ** 2 / np.maximum(N, 1), np.nan)
        var = np.nanvar(G, axis=0, ddof=1) if len(G) > 1 else np.full_like(D, np.nan)
        VE = np.where(N > 1, var / np.maximum(N, 1), np.nan)
    fallback = np.nanmedian(VE[N > 1]) if np.any(N > 1) else 1.0
    VE = np.where((N > 0) & ~(VE > 0), fallback, VE)
    for M in (V2, VE):
        np.fill_diagonal(M, 0)
    co.write_csv(out + ".D.csv", D, taxa); co.write_csv(out + ".V2.csv", V2, taxa); co.write_csv(out + ".VE.csv", VE, taxa)
    nstudy, weights = 0, []
    if labels:
        for name in sorted(set(labels)):
            sel = np.array([l == name for l in labels])
            names = [t for t, p in zip(taxa, P[sel].any(axis=0)) if p]
            ix = [taxa.index(t) for t in names]
            names, Mb = b2.complete_block(co.average(G[sel])[np.ix_(ix, ix)], names)
            if len(names) < 4:
                continue
            nstudy += 1
            co.write_csv(f"{out}.S{nstudy}.csv", Mb, names)
            weights.append(int(sel.sum()))
        open(out + ".Sw.txt", "w").write("\n".join(map(str, weights)) + "\n")
    rs = f"{HERE}/baselines2.R"
    if not os.path.exists(rs) or open(rs).read() != b2.R_SCRIPT:
        tmp = f"{rs}.{os.getpid()}"
        open(tmp, "w").write(b2.R_SCRIPT)
        os.replace(tmp, rs)
    t = time.time()
    try:  # R normally takes a few seconds; ape::additive has looped for hours on one SimPhy matrix
        subprocess.run(["Rscript", rs, out, str(nstudy)], capture_output=True, timeout=R_TIMEOUT)
    except subprocess.TimeoutExpired:
        open(out + ".add_status.txt", "w").write("timeout\n")
        subprocess.run(["Rscript", rs, out, str(nstudy)], capture_output=True, env=os.environ | {"SKIP_ADD": "1"})
    names = NAMES if nstudy > 1 else NAMES[2:]
    return {k: f"{out}.{k}.tre" for k in names}, round(time.time() - t, 2)

def run_one(d):
    if os.path.exists(f"{d}/extra.json"):
        return json.load(open(f"{d}/extra.json"))
    row = json.load(open(f"{d}/row.json"))
    taxa = read_taxa(d)
    trees, secs = r_methods(d, taxa, study_labels(d, row))
    secs = {"r_all": secs}
    t = time.time()
    p = subprocess.run([f"{HERE}/bin/tree-qmc-q", "-i", f"{d}/genes.tre", "-o", f"{d}/x.tqmc.tre"], capture_output=True)
    trees["tqmc"] = f"{d}/x.tqmc.tre" if p.returncode == 0 else None
    secs["tqmc"] = round(time.time() - t, 2)
    D, N = read_csv(f"{d}/m.D.csv"), read_csv(f"{d}/m.N.csv")
    jobs = {}
    for name, kw in (("q_full", {}), ("q_part", {"partial": True, "tol": TOL, "partial_weight": PW})):
        Q, topo, w, _ = qm.quartets(D, N, **kw)
        jobs[name] = (Q, topo, w, f"{d}/x.{name}.tre")
    for name, s in qm.run_wqmc_batch(jobs, taxa).items():
        trees[name] = f"{d}/x.{name}.tre" if s is not None else None
        secs[name] = None if s is None else round(s, 2)
    out = {k: row[k] for k in ("cond", "rep") if k in row} | {k: row[k] for k in ("ils", "gt") if k in row}
    out["trees"] = {k: (f if metrics.ok(f) else None) for k, f in trees.items()}
    out["secs"] = secs
    if DATASET == "onekp":  # scored against the full-data trees once every run is done (onekp_self)
        out["score"] = {k: ("FAIL" if f is None else {"nRF": None}) for k, f in out["trees"].items()}
    else:
        c = int(row["cond"][1]) if row["cond"].startswith("c") else 2
        groups = grid.cut_groups(dendropy.Tree.get(path=f"{d}/species.tre", schema="newick", rooting="force-rooted",
                                                   preserve_underscores=True), c)
        out["score"] = {k: metrics.score(f, f"{d}/species.tre", taxa, groups) for k, f in out["trees"].items()}
    json.dump(out, open(f"{d}/extra.json", "w"), indent=1)
    print(json.dumps({k: out.get(k) for k in ("ils", "rep", "gt", "cond")} |
                     {"nRF": {k: (v if v == "FAIL" else v["nRF"]) for k, v in out["score"].items()}}), flush=True)
    return out

def onekp_self(rows, dirs):
    """1KP: each extra method against the same method's tree on the full data."""
    full = next(r for r, d in zip(rows, dirs) if r["cond"] == "full")
    taxa = read_taxa(dirs[0])
    for r in rows:
        r["self"] = {k: (metrics.score(f, full["trees"][k], taxa) if f and full["trees"].get(k) else "FAIL")
                     for k, f in r["trees"].items()}
    return rows

def main():
    dirs = sorted(os.path.join(OUT, x) for x in os.listdir(OUT) if os.path.exists(os.path.join(OUT, x, "row.json")))
    with Pool(4) as pool:
        rows = pool.map(run_one, dirs)
    if DATASET == "onekp":
        rows = onekp_self(rows, dirs)
    os.makedirs(f"{HERE}/results/full", exist_ok=True)
    json.dump(rows, open(f"{HERE}/results/full/extras_{DATASET}.json", "w"), indent=1)

if __name__ == "__main__":
    main()
