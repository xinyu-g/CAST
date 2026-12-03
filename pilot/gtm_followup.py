"""GTM follow-ups (2026-11-18). Builds on gtm_baseline.py (run it first).

  grid       c2, c4, c8: GTM with {estimated oracle constraint trees (gtm/oracle<i>.tre), true constraint trees (true
             species tree restricted to each group)} x {ASTRID-SP, ASTRID-Cal, CAST, true species tree} as guide.
             Splits GTM's error into guide, constraint-tree and merge error; CAST as guide = "better guide".
  convexity  No new trees. Decompose starting trees (ASTRID-SP, ASTRID-Cal, NJ*) by centroid edges until every subset
             has <= 20 or <= 25 taxa, and into as many subsets as oracle groups (the gtm_baseline partition); record the
             fraction of subsets that are not convex in the true species tree (Steiner trees not vertex-disjoint),
             the fraction that are clades, and a greedy upper bound on the taxa to remove to make the partition
             convex. c2-c8 and r2-r8 (r conditions give starting trees with high error). Also GTM's bundled
             1000-taxon example (14 subset trees, true tree).
  sweep      c4, c8: oracle groups with a fraction p of taxa permuted between groups (sizes kept; p = 1 is a random
             partition). Constraint trees: ASTRAL-III on gene trees restricted to each group (no outgroups) and the
             true species tree restricted to each group; guides ASTRID-SP and CAST. No blending DTM is run.
  clade      Clade variants B and OB (data/full/njm_clade): GTM with centroid partition into 8 subsets (the number of
             backbone groups) and guides ASTRID-SP and ASTRID-Cal; constraint trees = ASTRAL-III on restricted genes.
  case       Pyron and fish case studies: centroid partition into subsets of <= 120 taxa (Smirnov & Warnow's subset
             size at 1000 taxa), guides ASTRID-SP and ASTRID-Cal; scored as in case_robust.py.

  python gtm_followup.py <mode> [workers]  ->  results/full/gtm_<mode>.json (one row per dataset)
"""
import json, os, random, subprocess, sys, time
from multiprocessing import Pool
MODE = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("/") else None
WORKERS = int(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2].isdigit() else 4
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gtm_baseline as gb  # sets sys.argv for njm/onekp
import dendropy
import grid, metrics, njm, onekp

sys.setrecursionlimit(50000)
HERE = gb.HERE
R = f"{HERE}/results/full"
GTM_RUN = f"{HERE}/gtm_run.py"
GUIDE_NJM = {"astrid_sp": "v2.spfill.tre", "astrid_cal": "cal1.astrid_cal.tre", "njs": "v2.njs.tre"}
GUIDE_RAND = {"astrid_sp": "m.spfill.tre", "astrid_cal": "cal1.astrid_cal.tre", "njs": "m.njs.tre"}


def jobs_njm(conds):
    return [(ils, rep, kind, cond) for cond in conds for ils in ("10M", "500K") for rep in range(1, 11)
            for kind in ("est", "true")]


def run_dir(cond, ils, rep, kind):
    return f"{HERE}/data/full/{'njm' if cond[0] == 'c' else 'njm_rand'}/{ils}_{rep}_{kind}_{cond}"


def gtm(guide, ctrees, out):
    r = subprocess.run([sys.executable, GTM_RUN, "-s", guide, "-t", *ctrees, "-o", out], capture_output=True, text=True)
    if r.returncode or not metrics.ok(out):
        return None
    return out


def score(f, sfile, taxa, groups=None):
    s = metrics.score(f, sfile, taxa, groups)
    return s if s == "FAIL" else s | metrics.fn_fp(f, sfile, taxa)


def restrict(tree_or_path, S, out):
    t = (dendropy.Tree.get(path=tree_or_path, schema="newick", rooting="force-unrooted", preserve_underscores=True)
         if isinstance(tree_or_path, str) else tree_or_path.clone(depth=1))
    t.retain_taxa_with_labels(set(S))
    open(out, "w").write((onekp.clean(t) if len(S) > 1 else f"{S[0]};") + "\n")
    return out


def utree(path):
    t = dendropy.Tree.get(path=path, schema="newick", rooting="force-unrooted", preserve_underscores=True)
    t.collapse_basal_bifurcation()
    return t


# ---------------------------------------------------------------------------------------------- convexity measures
def steiner(tree, S):
    """Internal nodes of the Steiner tree of leaf set S in an unrooted tree (rooted representation)."""
    S = set(S)
    cnt, out = {}, set()
    tot = len(S)
    for nd in tree.postorder_node_iter():
        cnt[nd] = (1 if nd.taxon.label in S else 0) if nd.is_leaf() else sum(cnt[c] for c in nd.child_nodes())
        if nd.is_leaf():
            continue
        dirs = sum(cnt[c] > 0 for c in nd.child_nodes()) + (nd.parent_node is not None and tot - cnt[nd] > 0)
        if dirs >= 2:
            out.add(nd)
    return out


def convexity(true_tree, parts):
    """Fraction of subsets not convex, fraction that are clades (one side of a split, or the whole tree), and a
    greedy upper bound on the number of taxa to remove so that the Steiner trees are vertex-disjoint."""
    allt = {l.taxon.label for l in true_tree.leaf_node_iter()}
    splits = {frozenset(l.taxon.label for l in nd.leaf_nodes()) for nd in true_tree.postorder_node_iter()}
    is_clade = lambda S: frozenset(S) in splits or frozenset(allt - set(S)) in splits or len(S) <= 1
    parts = [list(S) for S in parts]
    st = [steiner(true_tree, S) for S in parts]
    use = {}
    for i, N in enumerate(st):
        for nd in N:
            use.setdefault(nd, set()).add(i)
    bad = {i for nd, s in use.items() if len(s) > 1 for i in s}
    res = {"subsets": len(parts), "not_convex": len(bad), "clades": sum(is_clade(S) for S in parts)}
    over = lambda: sum(len(s) - 1 for s in use.values() if len(s) > 1)
    removed = 0
    cur = over()
    while cur > 0:
        best = None
        cand = {i for nd, s in use.items() if len(s) > 1 for i in s}
        for i in cand:
            for x in parts[i]:
                newN = steiner(true_tree, [y for y in parts[i] if y != x])
                d = sum(1 for nd in st[i] - newN if len(use[nd]) > 1) - sum(1 for nd in newN - st[i] if nd in use and use[nd])
                if best is None or d > best[0]:
                    best = (d, i, x, newN)
        _, i, x, newN = best
        for nd in st[i] - newN:
            use[nd].discard(i)
        for nd in newN - st[i]:
            use.setdefault(nd, set()).add(i)
        st[i] = newN
        parts[i] = [y for y in parts[i] if y != x]
        removed += 1
        cur = over()
    res["taxa_to_remove"] = removed
    return res


def centroid_cap(guide, taxa, cap):
    t0 = dendropy.Tree.get(path=guide, schema="newick", rooting="force-unrooted", preserve_underscores=True)
    parts, done = [sorted(taxa)], []
    while parts:
        S = parts.pop()
        if len(S) <= cap:
            done.append(S)
            continue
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
    return done


# ----------------------------------------------------------------------------------------------------------- modes
def job_grid(job):
    ils, rep, kind, cond = job
    d = run_dir(cond, ils, rep, kind)
    base = json.load(open(f"{d}/gtm.json"))
    st, _, taxa = njm.load(ils, rep, kind)
    groups = gb.oracle_groups(st, cond, ils, rep, kind)
    sfile = f"{d}/species.tre"
    tt = utree(sfile)
    gd = f"{d}/gtm"
    est_ct = [f"{gd}/oracle{i}.tre" for i in range(len(groups))]
    assert not base.get("oracle_unplaced") and all(os.path.exists(p) for p in est_ct)
    true_ct = [restrict(tt, S, f"{gd}/true{i}.tre") for i, S in enumerate(groups)]
    guides = gb.existing(d, "njm") | {"true": sfile}
    row = {"ils": ils, "rep": rep, "gt": kind, "cond": cond, "score": {}}
    for ck, ct in (("est", est_ct), ("true", true_ct)):
        for g in ("astrid_sp", "astrid_cal", "cast", "true"):
            out = gtm(guides[g], ct, f"{gd}/grid_{ck}_{g}.tre")
            row["score"][f"{ck}_ct/{g}"] = score(out, sfile, taxa, groups) if out else "FAIL"
    for m in ("astral", "astrid_sp", "astrid_cal", "cast"):
        row["score"][m] = score(guides[m], sfile, taxa, groups)
    return row


def job_convexity(job):
    ils, rep, kind, cond = job
    d = run_dir(cond, ils, rep, kind)
    st, _, taxa = njm.load(ils, rep, kind)
    groups = gb.oracle_groups(st, cond, ils, rep, kind)
    tt = utree(f"{d}/species.tre")
    files = GUIDE_NJM if cond[0] == "c" else GUIDE_RAND
    row = {"ils": ils, "rep": rep, "gt": kind, "cond": cond, "oracle": convexity(tt, groups), "starts": {}}
    for s, fn in files.items():
        f = f"{d}/{fn}"
        if not metrics.ok(f):
            continue
        r = {"nRF": metrics.fn_fp(f, f"{d}/species.tre", taxa)["nRF"]}
        for name, parts in (("cap20", centroid_cap(f, taxa, 20)), ("cap25", centroid_cap(f, taxa, 25)),
                            ("k", gb.centroid_partition(f, taxa, len(groups)))):
            r[name] = convexity(tt, parts)
        row["starts"][s] = r
    return row


def convexity_example():
    ex = os.path.realpath(f"{HERE}/../external/GTM/example")
    tt = utree(f"{ex}/true_tree.tre")
    parts = []
    for f in sorted(os.listdir(f"{ex}/subtrees")):
        t = dendropy.Tree.get(path=f"{ex}/subtrees/{f}", schema="newick", preserve_underscores=True)
        parts.append([l.taxon.label for l in t.leaf_node_iter()])
    taxa = [l.taxon.label for l in tt.leaf_node_iter()]
    guide_nrf = metrics.fn_fp(f"{ex}/guide_tree.tre", f"{ex}/true_tree.tre", taxa)["nRF"]
    return {"taxa": len(taxa), "guide_nRF": guide_nrf, "given_subsets": convexity(tt, parts),
            "centroid_cap120_guide": convexity(tt, centroid_cap(f"{ex}/guide_tree.tre", taxa, 120))}


P_SWEEP = [0.0, 0.05, 0.1, 0.2, 0.4, 1.0]


def job_sweep(job):
    ils, rep, kind, cond = job
    d = run_dir(cond, ils, rep, kind)
    st, _, taxa = njm.load(ils, rep, kind)
    groups = gb.oracle_groups(st, cond, ils, rep, kind)
    sfile = f"{d}/species.tre"
    tt = utree(sfile)
    gts = gb.gene_trees(f"{d}/genes.tre")
    guides = gb.existing(d, "njm")
    sd = f"{d}/gtm/sweep"
    os.makedirs(sd, exist_ok=True)
    row = {"ils": ils, "rep": rep, "gt": kind, "cond": cond, "p": {}}
    for p in P_SWEEP:
        rng = random.Random(f"gtm-sweep-{ils}-{rep}-{kind}-{cond}-{p}")
        lab = {t: i for i, S in enumerate(groups) for t in S}
        moved = rng.sample(taxa, round(p * len(taxa)))
        perm = [lab[t] for t in moved]
        rng.shuffle(perm)
        for t, g in zip(moved, perm):
            lab[t] = g
        parts = [sorted(t for t in taxa if lab[t] == i) for i in range(len(groups))]
        parts = [S for S in parts if S]
        r = {"moved_group": sum(lab[t] != i for i, S in enumerate(groups) for t in S), "convexity": convexity(tt, parts)}
        ct_est, unplaced = [], 0
        for i, S in enumerate(parts):
            ps, n = gb.constraint_tree(gts, S, [], f"{sd}/p{p}_{i}")
            ct_est += ps
            unplaced += n
        r["unplaced"] = unplaced
        ct_true = [restrict(tt, S, f"{sd}/p{p}_true{i}.tre") for i, S in enumerate(parts)]
        r["score"] = {}
        for ck, ct in (("est", ct_est), ("true", ct_true)):
            for g in ("astrid_sp", "cast"):
                out = gtm(guides[g], ct, f"{sd}/p{p}_{ck}_{g}.tre")
                r["score"][f"{ck}_ct/{g}"] = score(out, sfile, taxa, groups) if out else "FAIL"
        row["p"][str(p)] = r
    row["score"] = {m: score(guides[m], sfile, taxa, groups) for m in ("astral", "astrid_sp", "cast")}
    return row


def job_clade(name):
    d = f"{HERE}/data/full/njm_clade/{name}"
    base = json.load(open(f"{d}/row.json"))
    taxa = open(f"{d}/m.D.csv").readline().strip().split(",")[1:]
    sfile = f"{d}/species.tre"
    gts = gb.gene_trees(f"{d}/genes.tre")
    gd = f"{d}/gtm"
    os.makedirs(gd, exist_ok=True)
    row = {"run": name, "variant": base["variant"], "level": base["level"], "gt": base["gt"], "ils": base["ils"],
           "score": {}, "unplaced": {}}
    tr = base["trees"]
    for g in ("astrid_sp", "astrid_cal"):
        parts = gb.centroid_partition(tr[g], taxa, 8)
        ct, un = [], 0
        for i, S in enumerate(parts):
            ps, n = gb.constraint_tree(gts, S, [], f"{gd}/cen_{g}{i}")
            ct += ps
            un += n
        row["unplaced"][g] = un
        out = gtm(tr[g], ct, f"{gd}/gtm_centroid_{g}.tre")
        row["score"][f"gtm_centroid_{g}"] = score(out, sfile, taxa) if out else "FAIL"
    for m in ("astral", "asteroid", "astrid_sp", "astrid_cal", "cast"):
        row["score"][m] = score(tr[m], sfile, taxa)
    return row


CASES = ["pyron_Iguania", "pyron_Serpentes", "pyron_Squamata", "fish_Cichliformes_nuc", "fish_Cyprinodontiformes_nuc",
         "fish_Perciformes_nuc", "fish_Pleuronectiformes_nuc"]


def job_case(ds):
    import case_robust as cr
    d = f"{HERE}/data/full/{ds}"
    lab = cr.labels(ds)
    ids = sorted(lab)
    gts = gb.gene_trees(f"{d}/genes.tre")
    gd = f"{d}/gtm"
    os.makedirs(gd, exist_ok=True)
    row = {"ds": ds, "unplaced": {}, "subsets": {}, "secs": {}}
    if ds.startswith("pyron"):
        res = json.load(open(f"{R}/{ds}.json"))
    else:
        res = json.load(open(f"{R}/fish_v2_{ds.split('_')[1]}.json"))
    pick = res["cast_pick"] if res["cast_pick"].startswith("cast") else f"cast_{res['cast_pick']}"
    trees = {"astral": f"{d}/m.astral.tre", "asteroid": f"{d}/m.asteroid.bestTree.newick",
             "astrid_sp": f"{d}/m.astrid_sp.tre", "astrid_cal": f"{d}/m.astrid_cal.tre",
             "cast": f"{d}/m.{pick}.bestTree.newick"}
    for g in ("astrid_sp", "astrid_cal"):
        t0 = time.time()
        parts = centroid_cap(trees[g], ids, 120)
        ct, un = [], 0
        for i, S in enumerate(parts):
            ps, n = gb.constraint_tree(gts, S, [], f"{gd}/cen_{g}{i}")
            ct += ps
            un += n
        row["unplaced"][g], row["subsets"][g] = un, len(parts)
        trees[f"gtm_centroid_{g}"] = gtm(trees[g], ct, f"{gd}/gtm_centroid_{g}.tre")
        row["secs"][g] = round(time.time() - t0, 1)
    ok = {m: f for m, f in trees.items() if f and metrics.ok(f)}
    row["failed"] = sorted(set(trees) - set(ok))
    row["score"] = cr.evaluate(ok, ids, f"{d}/reference.tre", cr.groups_for(ids, lab))
    return row


def safe(fn):
    def w(job):
        try:
            r = fn(job)
            print(json.dumps({"job": job, "ok": True}), flush=True)
            return r
        except Exception as e:
            import traceback
            print(json.dumps({"job": job, "error": repr(e), "tb": traceback.format_exc()[-800:]}), flush=True)
            return {"job": job, "error": repr(e)}
    return w


def _grid(j): return safe(job_grid)(j)
def _conv(j): return safe(job_convexity)(j)
def _sweep(j): return safe(job_sweep)(j)
def _clade(j): return safe(job_clade)(j)
def _case(j): return safe(job_case)(j)


def main():
    if MODE == "grid":
        fn, jobs = _grid, jobs_njm(["c2", "c4", "c8"])
    elif MODE == "convexity":
        fn, jobs = _conv, jobs_njm(["c2", "c4", "c8", "r2", "r4", "r8"])
    elif MODE == "sweep":
        fn, jobs = _sweep, jobs_njm(["c4", "c8"])
    elif MODE == "clade":
        fn = _clade
        jobs = sorted(n for n in os.listdir(f"{HERE}/data/full/njm_clade") if n.split("_")[-1][:-1] in ("B", "OB"))
    elif MODE == "case":
        fn, jobs = _case, CASES
    else:
        sys.exit(__doc__)
    print(MODE, len(jobs), "jobs", flush=True)
    with Pool(WORKERS) as pool:
        rows = pool.map(fn, jobs, chunksize=1)
    out = {"rows": rows}
    if MODE == "convexity":
        out["gtm_example"] = convexity_example()
    json.dump(out, open(f"{R}/gtm_{MODE}.json", "w"), indent=1)
    print("done", MODE, sum("error" in r for r in rows), "errors", flush=True)


if __name__ == "__main__":
    main()
