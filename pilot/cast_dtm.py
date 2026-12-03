"""CAST-DTM pilot (2026-11-29): stage 2 of CAST by divide-and-conquer, on finished 1000-taxon datasets.

For each stage-1 tree (SP-tree, Cal-tree) used as guide:
  1. centroid-edge decomposition of the guide into disjoint taxon subsets of at most MAX taxa;
  2. the gene trees restricted to each subset (genes with fewer than 4 subset taxa dropped), and Asteroid -t from the
     guide restricted to the subset;
  3. GTM (gtm_run.py) merges the subset trees with the guide, and polytomies are resolved with the guide
     (study_refine.resolve_with).
A subset taxon that shares no gene of >= 4 subset taxa is attached at the root of its subset tree and placed with the
guide (resolve_with). With POLISH=<condition initials>, one full Asteroid search starts from the DTM tree. No choice between the two guides is made here (that needs the objective L on the full data); both are
scored. Times: decomposition + restriction, Asteroid summed over subsets and its maximum (the time with one core per
subset), GTM + resolution.

  python cast_dtm.py <runs comma list> [max sizes, e.g. 100,200] [workers]
      run = <ils>_<rep>_est_<cond> under data/full/njm1000/; needs genes.tre, species.tre, m.sp.tre / m.cal.tre
      ->  data/full/njm1000/<run>/dtm/, results/full/cast_dtm_pilot.json
"""
import json, os, subprocess, sys, time
from multiprocessing import Pool, current_process
import dendropy
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import metrics, study_refine

ASTEROID = f"{HERE}/bin/asteroid_v1.0_start"
DATA = f"{HERE}/data/full/njm1000"
RES = f"{HERE}/results/full/cast_dtm_pilot.json"
CORES = [int(x) for x in os.environ.get("CORES", "8,9,10").split(",")]
MIN_IDLE = int(os.environ.get("MIN_IDLE", "3"))
MEM_MARGIN_GB = 40
POLISH = os.environ.get("POLISH", "")  # condition initials to polish, e.g. "c" (study combination only)


def newick(t):
    return t.as_string(schema="newick", suppress_rooting=True, suppress_edge_lengths=True,
                       suppress_internal_node_labels=True).strip()


def decompose(guide, max_size):
    """Centroid-edge decomposition: split at the edge that divides the leaves most evenly, recursively, until every
    subset has at most max_size taxa. guide: dendropy tree; returns a list of label sets."""
    labels = frozenset(l.taxon.label for l in guide.leaf_node_iter())
    if len(labels) <= max_size:
        return [labels]
    n, best = len(labels), None
    for nd in guide.postorder_node_iter():
        if nd is guide.seed_node:
            continue
        below = frozenset(l.taxon.label for l in nd.leaf_nodes())
        k = max(len(below), n - len(below))
        if best is None or k < best[0]:
            best = (k, below)
    out = []
    for S in (best[1], labels - best[1]):
        sub = guide.extract_tree_with_taxa_labels(S)
        out += decompose(sub, max_size)
    return out


def mem_available_gb():
    for line in open("/proc/meminfo"):
        if line.startswith("MemAvailable:"):
            return int(line.split()[1]) / 1e6
    return 0.0


def run_subset(gene_trees, guide, S, pre):
    """Restrict the gene trees (list of (tree, label set)) to S, run Asteroid from the guide restricted to S;
    returns (tree path, secs, info)."""
    kept, seen = [], set()
    for g, labels in gene_trees:
        L = labels & S
        if len(L) >= 4:
            kept.append(newick(g.extract_tree_with_taxa_labels(L)) if len(L) < len(labels) else newick(g))
            seen |= L
    if len(seen) < 4 or not kept:  # nothing to search; keep the guide's subtree for this subset
        open(f"{pre}.tre", "w").write(newick(guide.extract_tree_with_taxa_labels(S)) + "\n")
        return f"{pre}.tre", 0.0, {"taxa": len(S), "genes": len(kept), "asteroid": False, "unplaced": len(S - seen)}
    start = guide.extract_tree_with_taxa_labels(seen)
    open(f"{pre}.genes.tre", "w").write("\n".join(kept) + "\n")
    open(f"{pre}.start.tre", "w").write(newick(start) + "\n")
    m2 = sum(len(l.split(",")) ** 2 for l in kept)
    while mem_available_gb() < 270 * m2 / 1e9 + MEM_MARGIN_GB:
        time.sleep(60)
    t = time.time()
    subprocess.run([ASTEROID, "-i", f"{pre}.genes.tre", "-p", pre, "-t", f"{pre}.start.tre"], check=True,
                   capture_output=True)
    secs = round(time.time() - t, 2)
    info = {"taxa": len(S), "genes": len(kept), "asteroid": True, "unplaced": len(S - seen)}
    if seen == S:
        return f"{pre}.bestTree.newick", secs, info
    # taxa that share no gene of >= 4 subset taxa: attach them at the root, then place them with the guide
    tns = dendropy.TaxonNamespace()
    t = dendropy.Tree.get(path=f"{pre}.bestTree.newick", schema="newick", taxon_namespace=tns,
                          rooting="force-unrooted")
    for x in sorted(S - seen):
        t.seed_node.new_child(taxon=tns.require_taxon(label=x))
    open(f"{pre}.star.tre", "w").write(newick(t) + "\n")
    open(f"{pre}.guideS.tre", "w").write(newick(guide.extract_tree_with_taxa_labels(S)) + "\n")
    study_refine.resolve_with(f"{pre}.star.tre", f"{pre}.guideS.tre", f"{pre}.tre")
    return f"{pre}.tre", secs, info


def dtm(run, guide_name, max_size):
    d = f"{DATA}/{run}"
    out = f"{d}/dtm"
    os.makedirs(out, exist_ok=True)
    tag = f"{guide_name}{max_size}"
    taxa = open(f"{d}/taxa.txt").read().split() if os.path.exists(f"{d}/taxa.txt") else None
    tns = dendropy.TaxonNamespace()
    guide = dendropy.Tree.get(path=f"{d}/m.{guide_name}.tre", schema="newick", taxon_namespace=tns,
                              rooting="force-unrooted")
    if taxa is None:
        taxa = sorted(l.taxon.label for l in guide.leaf_node_iter())
    t0 = time.time()
    subsets = decompose(guide, max_size)
    gene_trees = []
    for line in open(f"{d}/genes.tre"):
        if line.strip():
            g = dendropy.Tree.get(data=line, schema="newick", taxon_namespace=tns, rooting="force-unrooted")
            gene_trees.append((g, frozenset(l.taxon.label for l in g.leaf_node_iter())))
    prep = time.time() - t0
    trees, secs, infos = [], [], []
    for i, S in enumerate(subsets):
        t1 = time.time()
        f, s, info = run_subset(gene_trees, guide, set(S), f"{out}/{tag}.s{i}")
        prep += time.time() - t1 - s
        trees.append(f)
        secs.append(s)
        infos.append(info)
    t2 = time.time()
    gpath = f"{out}/{tag}.guide.tre"
    open(gpath, "w").write(newick(guide) + "\n")
    merged, err = study_refine.gtm(gpath, trees, f"{out}/{tag}.gtm.tre")
    row = {"run": run, "guide": guide_name, "max": max_size, "subsets": [i["taxa"] for i in infos],
           "genes": [i["genes"] for i in infos], "asteroid_used": sum(i["asteroid"] for i in infos),
           "unplaced": sum(i["unplaced"] for i in infos)}
    if merged is None:
        row["fail"] = "GTM: " + err.strip()[-200:]
        return row
    final, r0, r1, r2 = study_refine.resolve_with(merged, gpath, f"{out}/{tag}.tre")
    row["secs"] = {"prep": round(prep, 2), "asteroid_sum": round(sum(secs), 2), "asteroid_max": round(max(secs), 2),
                   "merge": round(time.time() - t2, 2)}
    row["resolved_gtm"] = round(r0, 4)
    row["nRF"] = metrics.fn_fp(final, f"{d}/species.tre", taxa)["nRF"]
    base = json.load(open(f"{d}/row.json"))
    row["ref"] = {m: base["score"][m]["nRF"] for m in ("cast", "cast_sp", "cast_cal", "astrid_sp", "astrid_cal",
                                                       "astral") if m in base["score"]}
    row["ref_secs"] = {m: base["secs"][m] for m in ("cast", "astral") if m in base["secs"]}
    if POLISH and base["cond"][0] in POLISH:  # one full Asteroid search started from the DTM tree
        need = 270 * sum(len(l.split(",")) ** 2 for l in open(f"{d}/genes.tre") if l.strip()) / 1e9
        while mem_available_gb() < min(need, 400) + MEM_MARGIN_GB:
            time.sleep(60)
        t3 = time.time()
        subprocess.run([ASTEROID, "-i", f"{d}/genes.tre", "-p", f"{out}/{tag}.polish", "-t", final], check=True,
                       capture_output=True)
        row["secs"]["polish"] = round(time.time() - t3, 2)
        row["nRF_polish"] = metrics.fn_fp(f"{out}/{tag}.polish.bestTree.newick", f"{d}/species.tre", taxa)["nRF"]
    return row


def init_worker():
    os.nice(19 - os.nice(0))
    k = (current_process()._identity or [1])[0] - 1
    os.sched_setaffinity(0, {CORES[k % len(CORES)]})


def job(args):
    while os.getloadavg()[0] > os.cpu_count() - MIN_IDLE:
        time.sleep(60)
    try:
        r = dtm(*args)
    except Exception as e:
        r = {"run": args[0], "guide": args[1], "max": args[2], "fail": repr(e)[-300:]}
    print(json.dumps(r), flush=True)
    return r


def main():
    runs = sys.argv[1].split(",")
    sizes = [int(x) for x in (sys.argv[2] if len(sys.argv) > 2 else "100,200").split(",")]
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    jobs = [(r, g, m) for r in runs for m in sizes for g in ("sp", "cal")
            if os.path.exists(f"{DATA}/{r}/m.{g}.tre")]
    with Pool(workers, initializer=init_worker) as pool:
        rows = pool.map(job, jobs, chunksize=1)
    old = json.load(open(RES)) if os.path.exists(RES) else []
    keys = {(r["run"], r["guide"], r["max"]) for r in rows}
    json.dump([r for r in old if (r["run"], r["guide"], r["max"]) not in keys] + rows, open(RES, "w"), indent=1)


if __name__ == "__main__":
    main()
