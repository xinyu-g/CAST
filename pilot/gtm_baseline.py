"""GTM baseline (2026-11-18): Guide Tree Merger (Smirnov & Warnow 2020, external/GTM at
commit 18e3bc9, default mode "convex") on the study-combination data c2, c4, c8 (data/full/njm) and the random-studies
control r2, r4, r8 (data/full/njm_rand), both heights, reps 1-10, true and estimated gene trees.

Per dataset, for each guide tree G in {ASTRID-SP, ASTRID-Cal} and each partition P:
  oracle    the groups that generated the data (grid.cut_groups on the true rooted species tree; on random studies
            the shuffled groups of njm_random_studies.random_presence, rebuilt with the same seed). Each constraint
            tree is ASTRAL-III on the gene trees (genes.tre, all genes) restricted to group + its study's outgroups,
            with the outgroups pruned afterwards. A gene belongs to a group's study when more than half of its taxa
            are in the group; the outgroups are that study's taxa outside the group.
  centroid  standard GTM decomposition of the guide tree: split the largest subset at the centroid edge of the
            guide restricted to it, until there are as many subsets as oracle groups. Constraint tree = ASTRAL-III
            on the gene trees restricted to the subset (no study is known).
Subsets of 3 or fewer taxa get a star tree. Scored with metrics.score against the true species tree with the oracle
groups (nRF, nQD, within/between edges), alongside ASTRAL-III, Asteroid -r 10, ASTRID-SP, ASTRID-Cal and CAST.

  python gtm_baseline.py [WORKERS] [conds, comma-separated]  ->  data/full/<set>/<run>/gtm/, gtm.json per run,
                                                                 results/full/gtm_baseline.json
"""
import json, os, random, subprocess, sys, time
from multiprocessing import Pool
WORKERS = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 4
CONDS = sys.argv[2].split(",") if len(sys.argv) > 2 and sys.argv[1].isdigit() else ["c2", "c4", "c8", "r2", "r4", "r8"]
HERE = os.path.dirname(os.path.abspath(__file__))
NJM_DIR = os.path.realpath(f"{HERE}/../downloads/simdata/njmerge_full")
sys.argv = [sys.argv[0], NJM_DIR, "10", "est,true"]  # njm and onekp parse argv at import; spawned workers see this
sys.path.insert(0, HERE)
import dendropy
import grid, metrics, njm, onekp, pilot

GTM = os.path.realpath(f"{HERE}/../external/GTM/gtm.py")
OUT = f"{HERE}/results/full/gtm_baseline.json"


def oracle_groups(st, cond, ils, rep, kind):
    c = int(cond[1:])
    sets = grid.cut_groups(st, c)
    if cond[0] == "c":
        return [sorted(S) for S in sets]
    taxa = sorted(l.taxon.label for l in st.leaf_node_iter())  # njm_random_studies.random_presence, first draw
    rng = random.Random(f"njm-rand-{ils}-{rep}-{kind}-r{c}")
    shuffled = taxa[:]
    rng.shuffle(shuffled)
    out, k = [], 0
    for S in sets:
        out.append(sorted(shuffled[k:k + len(S)]))
        k += len(S)
    return out


def gene_trees(gf):
    tns = dendropy.TaxonNamespace()
    return [dendropy.Tree.get(data=l, schema="newick", taxon_namespace=tns, rooting="force-unrooted",
                              preserve_underscores=True) for l in open(gf) if l.strip()]


def outgroups(gts, S):
    S, out = set(S), set()
    for t in gts:
        labs = {l.taxon.label for l in t.leaf_node_iter()}
        if len(labs & S) * 2 > len(labs):
            out |= labs - S
    return sorted(out)


def star(taxa):
    return "(" + ",".join(taxa) + ");" if len(taxa) > 1 else f"{taxa[0]};"


def constraint_tree(gts, S, extra, pre):
    """ASTRAL-III on the gene trees restricted to S + extra, then pruned to S. Returns (paths, taxa unplaced): taxa of S
    in no gene with >= 4 kept taxa (possible only for centroid subsets) become single-taxon constraint trees, which
    GTM then places by the guide tree."""
    keep = set(S) | set(extra)
    lines = []
    for t in gts:
        labs = {l.taxon.label for l in t.leaf_node_iter()}
        if len(labs & keep) >= 4:
            u = t.clone(depth=1)
            u.retain_taxa_with_labels(labs & keep)
            lines.append(onekp.clean(u))
    path = f"{pre}.tre"
    if len(S) <= 3 or not lines:
        open(path, "w").write(star(sorted(S)) + "\n")
        return [path], 0
    open(f"{pre}.genes.tre", "w").write("\n".join(lines) + "\n")
    subprocess.run(f"{pilot.ASTRAL3} -i {pre}.genes.tre -o {pre}.astral.tre 2> {pre}.astral.log", shell=True)
    t = dendropy.Tree.get(path=f"{pre}.astral.tre", schema="newick", rooting="force-unrooted", preserve_underscores=True)
    present = {l.taxon.label for l in t.leaf_node_iter()}
    t.retain_taxa_with_labels(present & set(S))
    missing = sorted(set(S) - present)
    open(path, "w").write(onekp.clean(t) + "\n")
    paths = [path]
    for k, x in enumerate(missing):
        paths.append(f"{pre}.single{k}.tre")
        open(paths[-1], "w").write(f"{x};\n")
    return paths, len(missing)


def centroid_partition(guide, taxa, k):
    t0 = dendropy.Tree.get(path=guide, schema="newick", rooting="force-unrooted", preserve_underscores=True)
    parts = [sorted(taxa)]
    while len(parts) < k:
        parts.sort(key=len)
        S = parts.pop()
        if len(S) < 4:
            parts.append(S)
            break
        t = t0.clone(depth=1)
        t.retain_taxa_with_labels(set(S))
        best = None
        for nd in t.postorder_node_iter():
            if nd is t.seed_node:
                continue
            side = sorted(l.taxon.label for l in nd.leaf_nodes())
            sc = max(len(side), len(S) - len(side))
            if best is None or sc < best[0]:
                best = (sc, side)
        A = best[1]
        parts += [A, sorted(set(S) - set(A))]
    return parts


def run_gtm(guide, ctrees, out):
    r = subprocess.run([sys.executable, GTM, "-s", guide, "-t", *ctrees, "-o", out], capture_output=True, text=True)
    if r.returncode or not metrics.ok(out):
        return None, r.stderr[-500:]
    return out, None


def existing(d, setname):
    px = "v2" if setname == "njm" else "m"
    cal = json.load(open(f"{d}/cal1.json"))
    cast = f"{d}/cal1.cast_cal.bestTree.newick" if cal["pick"] == "cast_cal" else f"{d}/{px}.cast_sp.bestTree.newick"
    return {"astral": f"{d}/m.astral.tre", "asteroid": f"{d}/m.asteroid.bestTree.newick",
            "astrid_sp": f"{d}/{px}.spfill.tre", "astrid_cal": f"{d}/cal1.astrid_cal.tre", "cast": cast}


def run_one(job):
    ils, rep, kind, cond = job
    setname = "njm" if cond[0] == "c" else "njm_rand"
    d = f"{HERE}/data/full/{setname}/{ils}_{rep}_{kind}_{cond}"
    res = f"{d}/gtm.json"
    if os.path.exists(res):
        return json.load(open(res))
    t0 = time.time()
    gd = f"{d}/gtm"
    os.makedirs(gd, exist_ok=True)
    st, _, taxa = njm.load(ils, rep, kind)
    sfile = f"{d}/species.tre"
    groups = oracle_groups(st, cond, ils, rep, kind)
    assert sorted(t for g in groups for t in g) == taxa
    gts = gene_trees(f"{d}/genes.tre")
    trees = existing(d, setname)
    row = {"ils": ils, "rep": rep, "gt": kind, "cond": cond, "group_sizes": [len(g) for g in groups],
           "outgroups": [], "errors": {}}
    # oracle constraint trees (shared by both guides)
    oracle_ct = []
    for i, S in enumerate(groups):
        O = outgroups(gts, S)
        row["outgroups"].append(len(O))
        p, nmiss = constraint_tree(gts, S, O, f"{gd}/oracle{i}")
        oracle_ct += p
        row["oracle_unplaced"] = row.get("oracle_unplaced", 0) + nmiss
    for g in ("astrid_sp", "astrid_cal"):
        guide = trees[g]
        out, err = run_gtm(guide, oracle_ct, f"{gd}/gtm_oracle_{g}.tre")
        trees[f"gtm_oracle_{g}"] = out
        if err:
            row["errors"][f"oracle_{g}"] = err
        parts = centroid_partition(guide, taxa, len(groups))
        ct, row[f"centroid_{g}_unplaced"] = [], 0
        for i, S in enumerate(parts):
            p, nmiss = constraint_tree(gts, S, [], f"{gd}/cen_{g}{i}")
            ct += p
            row[f"centroid_{g}_unplaced"] += nmiss
        out, err = run_gtm(guide, ct, f"{gd}/gtm_centroid_{g}.tre")
        trees[f"gtm_centroid_{g}"] = out
        row[f"centroid_{g}_sizes"] = sorted((len(S) for S in parts), reverse=True)
        if err:
            row["errors"][f"centroid_{g}"] = err
    # per-group ASTRAL trees alone: how good are the constraint trees inside their groups
    row["oracle_constraint_fn"] = constraint_quality(oracle_ct[:len(groups)] if not row["oracle_unplaced"] else [],
                                                     groups, st, taxa)
    row["score"] = {}
    for m, f in trees.items():
        s = metrics.score(f, sfile, taxa, groups)
        row["score"][m] = s if s == "FAIL" else s | metrics.fn_fp(f, sfile, taxa)
    row["secs"] = round(time.time() - t0, 1)
    json.dump(row, open(res, "w"), indent=1)
    print(json.dumps({"run": os.path.basename(d), "secs": row["secs"],
                      "nRF": {m: (v if v == "FAIL" else v["nRF"]) for m, v in row["score"].items()}}), flush=True)
    return row


def constraint_quality(paths, groups, st, taxa):
    """Total [missed, total] true splits within the groups, over the oracle constraint trees (each against the true
    tree restricted to its group)."""
    miss = tot = 0
    for p, S in zip(paths, groups):
        if len(S) < 4:
            continue
        t = st.clone(depth=1)
        t.retain_taxa_with_labels(set(S))
        ts = metrics.read_splits(t, sorted(S))
        es = metrics.read_splits(p, sorted(S))
        miss += len(ts - es)
        tot += len(ts)
    return [miss, tot]


def safe_run(job):
    try:
        return run_one(job)
    except Exception as e:
        print(json.dumps({"job": job, "error": repr(e)}), flush=True)
        return {"job": job, "error": repr(e)}


def main():
    jobs = [(ils, rep, kind, cond) for cond in CONDS for ils in ("10M", "500K") for rep in range(1, 11)
            for kind in ("est", "true")]
    print(len(jobs), "datasets,", WORKERS, "workers", flush=True)
    with Pool(WORKERS) as pool:
        rows = pool.map(safe_run, jobs)
    json.dump(rows, open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()
