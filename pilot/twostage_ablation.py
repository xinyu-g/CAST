"""Starting-tree ablation for two-stage.

Two-stage runs Asteroid from a starting tree. The existing runs start it from calibrated fill-in (calfill). Here the
same Asteroid call (no -r, only -t) is started from other trees on the same genes.tre, so the question is whether
H3's gain needs the calibration or only a reasonable start:

  calfill   m.calfill.fillfme.tre again; repeats the existing twostage run, so its difference to row.json's
            twostage is the run-to-run noise of Asteroid
  calpy     m.calpy.spr.tre (calibrated ASTRID-2 in Python)
  tri       triangle fill + FastME (tf.tri.tre; built with tree_free.triangle_fill if missing)
  xia       Xia stand-in, calpy without calibration (tf.xia.spr.tre; built with tree_free.xia if missing)
  bionjs    m.bionjs.tre (fails where BioNJ* failed, i.e. disconnected matrices)
  bl        branch-length fill: calpy's schedule with each fill = the current tree's least-squares path lengths
            (skims/columbicola_variants.ls_path_lengths), started from UPGMA*
  upgma     UPGMA* itself (m.calpy.upgma.tre), a weak start
  hyb       hybrid fill (tree_free.hyb, experiment 2); run after tree_free.py ... hyb, so its tree is reused
  bnd_*     bound-constrained refill (M1, tree_free.bnd); the tree from tree_free.py ... bnd_* is reused
  pos*      fixed-position fill (tree_free.pos_fill); likewise reused
  random    a random binary tree (seeded by the run name), the control for "any start"

Each run dir gets ablate.json; rows go to results/full/twostage_ablation_<dataset>.json. Existing files are not
changed except that missing tf.tri / tf.xia trees are written next to the others (tf.json is not touched).

  python twostage_ablation.py njm|simphy|astral2 [starts] [workers]
"""
import json, os, random, re, subprocess, sys, time
from multiprocessing import Pool
import numpy as np
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # abspath keeps /tmp/proj_pilot for unquoted shell-outs
import grid, metrics, corrected as co, tree_free as tf

HERE = os.path.dirname(os.path.abspath(__file__))
ASTEROID = f"{HERE}/bin/asteroid_v1.0_start"
STARTS = ["calfill", "calpy", "tri", "xia", "bionjs", "bl", "upgma", "random"]
PATTERNS = tf.PATTERNS


def ls_path_lengths(D, tree_file, taxa):
    """Copy of skims/columbicola_variants.ls_path_lengths (that module parses argv at import)."""
    n = len(taxa)
    splits = list(metrics.read_splits(tree_file, taxa))
    S = np.zeros((len(splits), n))
    for k, s in enumerate(splits):
        S[k, list(s)] = 1
    iu, ju = np.triu_indices(n, 1)
    A = np.hstack([np.abs(S[:, iu] - S[:, ju]).T, np.zeros((len(iu), n))])
    A[np.arange(len(iu)), len(splits) + iu] = 1
    A[np.arange(len(iu)), len(splits) + ju] = 1
    obs = ~np.isnan(D[iu, ju])
    w = np.clip(np.linalg.lstsq(A[obs], D[iu, ju][obs], rcond=None)[0], 0, None)
    P = np.zeros((n, n))
    P[iu, ju] = P[ju, iu] = A @ w
    return P


def bl_fill(D, taxa, prefix):
    rs = f"{HERE}/fastme_fill.R"
    if not os.path.exists(rs):
        open(rs, "w").write(co.FASTME_R)
    tree = f"{prefix}.upgma.tre"
    open(tree, "w").write(co.upgma_star(D, taxa) + "\n")
    for step in ("nni", "spr"):
        F = np.where(np.isnan(D), ls_path_lengths(D, tree, taxa), D)
        np.fill_diagonal(F, 0)
        co.write_csv(f"{prefix}.{step}.csv", F, taxa)
        out = f"{prefix}.{step}.tre"
        subprocess.run(["Rscript", rs, f"{prefix}.{step}.csv", out, step], capture_output=True)
        if not metrics.ok(out):
            return None
        tree = out
    return tree


def random_tree(taxa, seed):
    """Random binary unrooted topology by random stepwise addition."""
    rng = random.Random(seed)
    order = taxa[:]
    rng.shuffle(order)
    children = {"n0": order[:3]}  # star on the first 3 leaves
    nxt = 1
    for t in order[3:]:
        # subdivide the edge above a random child of a random internal node
        parent = rng.choice(list(children))
        child = rng.choice(children[parent])
        mid = f"n{nxt}"; nxt += 1
        children[parent][children[parent].index(child)] = mid
        children[mid] = [child, t]
    def nwk(v):
        return v if v not in children else "(" + ",".join(nwk(c) for c in children[v]) + ")"
    return nwk("n0") + ";"


def start_tree(s, d, D, taxa, name):
    """Path of the starting tree for start s in run dir d, building it if needed; None if it cannot be had."""
    if s == "calfill":
        f = f"{d}/m.calfill.fillfme.tre"
    elif s == "calpy":
        f = f"{d}/m.calpy.spr.tre"
    elif s == "bionjs":
        f = f"{d}/m.bionjs.tre"
    elif s == "upgma":
        f = f"{d}/m.calpy.upgma.tre"
    elif s == "tri":
        f = f"{d}/tf.tri.tre"
        if not metrics.ok(f):
            F, _ = tf.triangle_fill(D)
            f = tf.fastme(F, taxa, f"{d}/tf.tri")
    elif s == "xia":
        f = f"{d}/tf.xia.spr.tre"
        if not metrics.ok(f):
            f = tf.xia(D, taxa, f"{d}/tf.xia")
    elif s == "bl":
        f = f"{d}/ab.bl.spr.tre"
        if not metrics.ok(f):
            f = bl_fill(D, taxa, f"{d}/ab.bl")
    elif s == "hyb":
        f = f"{d}/tf.hyb.spr.tre"
        if not metrics.ok(f):
            f, _ = tf.hyb(D, taxa, f"{d}/tf.hyb")
    elif s in tf.BND or s in tf.POS:
        j = json.load(open(f"{d}/tf.json")) if os.path.exists(f"{d}/tf.json") else {}
        f = j.get("trees", {}).get(s)
        if not metrics.ok(f):
            f = tf.bnd_method(s, D, taxa, d)[0] if s in tf.BND else tf.pos_fill(D, taxa, f"{d}/tf.{s}", *tf.POS[s])[0]
    elif s == "random":
        f = f"{d}/ab.random.tre"
        open(f, "w").write(random_tree(taxa, f"ablate-{name}") + "\n")
    else:
        raise ValueError(s)
    return f if metrics.ok(f) else None


def run_one(job):
    d, starts = job
    name = os.path.basename(d)
    row = json.load(open(f"{d}/row.json"))
    out = json.load(open(f"{d}/ablate.json")) if os.path.exists(f"{d}/ablate.json") else \
        {k: row[k] for k in ("ils", "rep", "gt", "cond") if k in row} | {"start": {}, "two": {}, "secs": {}}
    todo = [s for s in starts if s not in out["two"]]
    if not todo:
        return out
    taxa = tf.read_taxa(d)
    D = tf.read_csv(f"{d}/m.D.csv")
    c = int(row["cond"][1]) if row["cond"].startswith("c") else 2
    groups = grid.cut_groups(dendropy.Tree.get(path=f"{d}/species.tre", schema="newick", rooting="force-rooted",
                                               preserve_underscores=True), c)
    for s in todo:
        st = start_tree(s, d, D, taxa, name)
        out["start"][s] = metrics.score(st, f"{d}/species.tre", taxa, groups)
        if st is None:
            out["two"][s] = "FAIL"
        else:
            t = time.time()
            pre = f"{d}/ab.two_{s}"
            subprocess.run([ASTEROID, "-i", f"{d}/genes.tre", "-p", pre, "-t", st], capture_output=True)
            out["secs"][s] = round(time.time() - t, 2)
            out["two"][s] = metrics.score(f"{pre}.bestTree.newick", f"{d}/species.tre", taxa, groups)
        json.dump(out, open(f"{d}/ablate.json", "w"), indent=1)
    print(json.dumps({"run": name} | {"nRF": {k: (v if v == "FAIL" else v["nRF"]) for k, v in out["two"].items()}}),
          flush=True)
    return out


def main():
    dataset = sys.argv[1]
    starts = sys.argv[2].split(",") if len(sys.argv) > 2 else STARTS
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    base, pat = PATTERNS[dataset]
    dirs = sorted(os.path.join(base, x) for x in os.listdir(base)
                  if re.match(pat, x) and os.path.exists(os.path.join(base, x, "row.json")))
    if dataset == "simphy":
        dirs = [x for x in dirs if 4 <= int(os.path.basename(x).split("_")[1]) <= 13]
    only = os.environ.get("AB_ONLY")  # smoke tests: comma list of run-dir names
    if only:
        dirs = [x for x in dirs if os.path.basename(x) in only.split(",")]
    print(len(dirs), "run dirs", flush=True)
    with Pool(workers) as pool:
        rows = pool.map(run_one, [(x, starts) for x in dirs])
    if not only:
        tag = os.environ.get("AB_TAG", "")  # new experiments write a new rows file (e.g. AB_TAG=_m1)
        json.dump(rows, open(f"{HERE}/results/full/twostage_ablation_{dataset}{tag}.json", "w"), indent=1)


if __name__ == "__main__":
    main()
