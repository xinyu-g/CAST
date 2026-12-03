"""Tree-free and uncalibrated imputation baselines on the finished run directories.

  tri_fme   JolyTree triangle fill (min over x of d_xu + d_xv, observed entries only),
            then FastME with NNI + SPR
  hyb       hybrid: triangle rule where a pair has a shared observed neighbour, calibrated a + b * t elsewhere,
            on calpy's schedule (experiment 2 of the 2026-11-07 plan)
  xia       Xia (2018)-style refill, our stand-in for DAMBE: calpy's schedule (UPGMA*, fill + FastME NNI, fill +
            FastME NNI + SPR) with the fill = the current tree's internode distance, i.e. a = 0, b = 1 fixed.
            It is calpy without the calibration step, so xia - calpy is the calibration ablation.
  ae_fme    Bhattacharjee & Bayzid 2020 autoencoder (pilot/bb2020/ae.py), then FastME with NNI + SPR
  mf_fme    their matrix factorization (pilot/bb2020/mf.py), then FastME with NNI + SPR
  pos*_max / pos*_bl  fixed-position fill alpha * U + (1 - alpha) * L (alpha = 0.5, 0.75, 1) on witness cells;
            no-witness cells get 2 * max (one FastME; pos100_max = tri_fme) or the current tree's bl (calpy schedule)
  bnd_*     bound-constrained refill (M1): the current tree's estimate clipped
            into [L, U] from the observed entries, on calpy's schedule. bnd_bl / bnd_cal: least-squares path
            lengths / calibrated a + b * t; bnd_bl_it: SPR refills until the topology is stable (at most 5);
            bnd_bl_soft: interval widened by 10%; bnd_bl_bionj: started from BioNJ* (UPGMA* where it failed)
AE and MF see D / max(observed D): the AE's sigmoid output cannot exceed 1 and internode distances are integers
up to ~30. Imputed values are scaled back before FastME. Neither original scales its input; this is our change.

Each run dir gets tf.json; rows are collected in results/full/tree_free_<dataset>.json.

  python tree_free.py njm|simphy|astral2 METHODS [workers]     e.g. python tree_free.py njm tri_fme,xia,ae_fme 3
Run dirs: njm = data/full/njm/*_est_{c2,c4,c8,u2}; astral2 likewise; simphy = data/full/simphy/*_est_c{2,4,8}_b{0,0.3,0.6} (reps 4-13).
"""
import json, os, re, subprocess, sys, time
from multiprocessing import Pool
import numpy as np
import dendropy
sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import grid, metrics, corrected as co

HERE = os.path.dirname(os.path.realpath(__file__))
BB_PY = os.path.expanduser("~/miniconda3/envs/bb2020/bin/python")
FULL = os.environ.get("FULL_DIR", "full")  # full_fix = mirror with the fixed matrix
PATTERNS = {"njm": (f"{HERE}/data/{FULL}/njm", r"^(10M|500K)_\d+_est_(c2|c4|c8|u2)$"),
            "simphy": (f"{HERE}/data/{FULL}/simphy", r"^(mod|high)_\d+_est_c[248]_b(0|0\.3|0\.6)$"),
            "astral2": (f"{HERE}/data/{FULL}/astral2", r"^(high|low)_\d+_est_(c2|c4|c8|u2)$")}

def read_csv(path):
    return np.array([[np.nan if x == "NA" else float(x) for x in l.strip().split(",")[1:]] for l in list(open(path))[1:]])

def read_taxa(d):
    return open(f"{d}/m.D.csv").readline().strip().split(",")[1:]

def triangle_fill(D, big=None):
    """Missing d_uv = min over x with d_xu and d_xv observed of d_xu + d_xv (JolyTree v2.0). Only observed entries
    are used. Pairs with no such x get big (default 2 * max(observed); hyb passes NaN to fill them itself).
    Returns the filled matrix and the fallback count."""
    n = len(D)
    obs = np.where(np.isnan(D), np.inf, D)
    np.fill_diagonal(obs, np.inf)  # x must differ from u and v
    F = D.copy()
    fallback = 0
    big = 2 * np.nanmax(D) if big is None else big
    for u, v in zip(*np.where(np.triu(np.isnan(D), 1))):
        s = obs[u] + obs[v]
        best = s.min()
        if not np.isfinite(best):
            best, fallback = big, fallback + 1
        F[u, v] = F[v, u] = best
    np.fill_diagonal(F, 0)
    return F, fallback

def fastme(F, taxa, prefix):
    rs = f"{HERE}/fastme_fill.R"
    if not os.path.exists(rs):
        open(rs, "w").write(co.FASTME_R)
    co.write_csv(prefix + ".csv", F, taxa)
    subprocess.run(["Rscript", rs, prefix + ".csv", prefix + ".tre", "spr"], capture_output=True)
    return prefix + ".tre" if metrics.ok(prefix + ".tre") else None

def xia(D, taxa, prefix):
    """calpy (corrected.astrid_py) with the calibrated fill replaced by the raw internode distance."""
    tree = f"{prefix}.upgma.tre"
    open(tree, "w").write(co.upgma_star(D, taxa) + "\n")
    rs = f"{HERE}/fastme_fill.R"
    if not os.path.exists(rs):
        open(rs, "w").write(co.FASTME_R)
    for step in ("nni", "spr"):
        F = np.where(np.isnan(D), co.internode(tree, taxa), D)
        np.fill_diagonal(F, 0)
        co.write_csv(f"{prefix}.{step}.csv", F, taxa)
        out = f"{prefix}.{step}.tre"
        subprocess.run(["Rscript", rs, f"{prefix}.{step}.csv", out, step], capture_output=True)
        if not metrics.ok(out):
            return None
        tree = out
    return tree

def hyb(D, taxa, prefix):
    """Hybrid fill: the triangle rule where a pair has a shared observed
    neighbour, the calibrated fill a + b * t for the rest, on calpy's schedule (UPGMA*, fill + FastME NNI, fill +
    FastME NNI + SPR). Triangle values stay fixed; only the remaining pairs are refilled from each new tree. a and
    b are fit on the observed entries, as in calpy. Returns (tree file or None, number of calibrated pairs)."""
    T, fb = triangle_fill(D, big=np.nan)
    tree = f"{prefix}.upgma.tre"
    open(tree, "w").write(co.upgma_star(D, taxa) + "\n")
    rs = f"{HERE}/fastme_fill.R"
    if not os.path.exists(rs):
        open(rs, "w").write(co.FASTME_R)
    for step in ("nni", "spr"):
        F = np.where(np.isnan(T), co.calibrated_fill(D, co.internode(tree, taxa)), T)
        np.fill_diagonal(F, 0)
        co.write_csv(f"{prefix}.{step}.csv", F, taxa)
        out = f"{prefix}.{step}.tre"
        subprocess.run(["Rscript", rs, f"{prefix}.{step}.csv", out, step], capture_output=True)
        if not metrics.ok(out):
            return None, fb
        tree = out
    return tree, fb

def bounds(D):
    """Interval for every pair from the observed entries, over witnesses x (d_xu and d_xv observed):
    L = max_x |d_xu - d_xv|, U = min_x d_xu + d_xv. Pairs with no witness get L = 0, U = inf.
    Returns L, U and the witness counts W."""
    n = len(D)
    O = ~np.isnan(D)
    np.fill_diagonal(O, False)
    X = np.where(O, D, np.nan)
    W = O.astype(int) @ O.astype(int)
    L, U = np.zeros((n, n)), np.full((n, n), np.inf)
    for u in range(n):
        both = O[u][None, :] & O  # row v: x with d_ux and d_vx observed
        diff = np.where(both, np.abs(X[u][None, :] - X), -np.inf).max(axis=1)
        L[u] = np.where(np.isfinite(diff), diff, 0.0)
        U[u] = np.where(both, X[u][None, :] + X, np.inf).min(axis=1)
    return L, U, W

def bnd(D, taxa, prefix, est, start=None, rounds=1, soft=0.0, sat=None, tau=None):
    """Bound-constrained refill (M1). Each missing cell gets the interval
    [L, U] from the observed entries (tree_free.bounds) and a point estimate from the current tree; the fill is the
    estimate clipped into the interval. est = "bl" (least-squares path lengths fit on the observed cells) or "cal"
    (calibrated a + b * internode count). Schedule as calpy: start tree (UPGMA* if None), fill + FastME NNI, fill +
    FastME NNI + SPR; rounds > 1 repeats the SPR step until the topology stops changing (at most rounds SPR steps).
    soft widens the interval to [L (1 - soft), U (1 + soft)]. sat (bool matrix) marks cells missing because of
    saturation; they get L >= tau. Returns (tree file or None, info)."""
    import twostage_ablation as ta  # circular at module level (it imports this module)
    L, U, W = bounds(D)
    L, U = L * (1 - soft), U * (1 + soft)
    if sat is not None:
        L = np.where(sat, np.maximum(L, tau), L)
        U = np.maximum(U, L)  # a saturated cell may have a witness sum below tau; the saturation bound wins
    miss = np.isnan(D)
    np.fill_diagonal(miss, False)
    if start is None:
        start = f"{prefix}.upgma.tre"
        open(start, "w").write(co.upgma_star(D, taxa) + "\n")
    rs = f"{HERE}/fastme_fill.R"
    if not os.path.exists(rs):
        open(rs, "w").write(co.FASTME_R)
    tree, steps = start, ["nni"] + [f"spr{k}" if k else "spr" for k in range(rounds)]
    info = {"witness_frac": round(float((W[miss] > 0).mean()), 4) if miss.any() else None, "spr_steps": 0}
    for step in steps:
        T = ta.ls_path_lengths(D, tree, taxa) if est == "bl" else co.calibrated_fill(D, co.internode(tree, taxa))
        C = np.clip(T, L, U)
        if miss.any():
            info |= {"clip_low": round(float((T[miss] < L[miss]).mean()), 4),
                     "clip_high": round(float((T[miss] > U[miss]).mean()), 4)}
        F = np.where(miss, C, D)
        np.fill_diagonal(F, 0)
        co.write_csv(f"{prefix}.{step}.csv", F, taxa)
        out = f"{prefix}.{step}.tre"
        subprocess.run(["Rscript", rs, f"{prefix}.{step}.csv", out, "nni" if step == "nni" else "spr"], capture_output=True)
        if not metrics.ok(out):
            return None, info
        info["spr_steps"] += step != "nni"
        same = step not in ("nni", "spr") and set(metrics.read_splits(out, taxa)) == set(metrics.read_splits(tree, taxa))
        tree = out
        if same:
            break
    return tree, info

BND = {"bnd_bl": dict(est="bl"), "bnd_cal": dict(est="cal"), "bnd_bl_it": dict(est="bl", rounds=5),
       "bnd_bl_soft": dict(est="bl", soft=0.1), "bnd_bl_bionj": dict(est="bl")}
BND_PREFIX = {"bnd_bl": "bbl", "bnd_cal": "bcal", "bnd_bl_it": "bblit", "bnd_bl_soft": "bbls", "bnd_bl_bionj": "bblb"}

def bnd_method(m, D, taxa, d):
    """Run M1 variant m in run dir d; the BioNJ* start falls back to UPGMA* where BioNJ* failed."""
    kw = dict(BND[m])
    info = {}
    if m == "bnd_bl_bionj":
        if metrics.ok(f"{d}/m.bionjs.tre"):
            kw["start"] = f"{d}/m.bionjs.tre"
        else:
            info["start"] = "upgma_fallback"
    tre, i = bnd(D, taxa, f"{d}/tf.{BND_PREFIX[m]}", **kw)
    return tre, info | i

def pos_fill(D, taxa, prefix, alpha, nowit):
    """Fixed-position fill (cheap tests): a missing cell with a witness gets
    alpha * U + (1 - alpha) * L. nowit = "max": cells with no witness get 2 * max(observed) and FastME runs once
    (alpha = 1 is then the triangle fill). nowit = "bl": witness cells stay fixed and the no-witness cells are
    refilled with the current tree's least-squares path lengths on calpy's schedule (as hyb, with bl for cal).
    Returns (tree file or None, info)."""
    import twostage_ablation as ta
    L, U, W = bounds(D)
    miss = np.isnan(D)
    np.fill_diagonal(miss, False)
    wit = miss & (W > 0)
    base = np.where(wit, alpha * np.where(wit, U, 0) + (1 - alpha) * L, np.nan)
    base = np.where(miss, base, D)
    np.fill_diagonal(base, 0)
    info = {"no_witness_pairs": int((miss & (W == 0)).sum() // 2)}
    if nowit == "max":
        F = np.where(np.isnan(base), 2 * np.nanmax(D), base)
        return fastme(F, taxa, prefix), info
    tree = f"{prefix}.upgma.tre"
    open(tree, "w").write(co.upgma_star(D, taxa) + "\n")
    rs = f"{HERE}/fastme_fill.R"
    if not os.path.exists(rs):
        open(rs, "w").write(co.FASTME_R)
    for step in ("nni", "spr"):
        F = np.where(np.isnan(base), ta.ls_path_lengths(D, tree, taxa), base)
        np.fill_diagonal(F, 0)
        co.write_csv(f"{prefix}.{step}.csv", F, taxa)
        out = f"{prefix}.{step}.tre"
        subprocess.run(["Rscript", rs, f"{prefix}.{step}.csv", out, step], capture_output=True)
        if not metrics.ok(out):
            return None, info
        tree = out
    return tree, info

POS = {"pos50_max": (0.5, "max"), "pos75_max": (0.75, "max"), "pos100_max": (1.0, "max"),
       "pos50_bl": (0.5, "bl"), "pos75_bl": (0.75, "bl"), "pos100_bl": (1.0, "bl")}

def bb_fill(D, method, prefix, seed):
    """AE or MF on D / max(observed), rescaled back. Returns (filled matrix or None, info)."""
    if not np.isnan(D).any():  # complete matrix (u2 and full): nothing to impute, FastME runs on D itself
        return D.copy(), {"complete": True}
    scale = np.nanmax(D)
    np.save(prefix + ".in.npy", D / scale)
    r = subprocess.run([BB_PY, "-I", f"{HERE}/bb2020/{method}.py", prefix + ".in.npy", prefix + ".out.npy", str(seed)],
                       capture_output=True, text=True)
    open(prefix + ".log", "w").write(r.stdout[-2000:] + r.stderr[-4000:])
    if r.returncode != 0 or not os.path.exists(prefix + ".out.npy"):
        return None, {"error": r.stderr[-300:]}
    F = np.load(prefix + ".out.npy") * scale
    miss = np.isnan(D)
    np.fill_diagonal(F, 0)
    return F, {"scale": float(scale), "imputed_min": round(float(F[miss].min()), 3),
               "imputed_max": round(float(F[miss].max()), 3), "negative": int((F[miss] < 0).sum() // 2)}

def run_one(job):
    d, methods = job
    row = json.load(open(f"{d}/row.json"))
    out = json.load(open(f"{d}/tf.json")) if os.path.exists(f"{d}/tf.json") else \
        {k: row[k] for k in ("ils", "rep", "gt", "cond") if k in row} | {"trees": {}, "secs": {}, "info": {}, "score": {}}
    todo = [m for m in methods if m not in out["score"]]
    if not todo:
        return out
    taxa = read_taxa(d)
    D = read_csv(f"{d}/m.D.csv")
    c = int(row["cond"][1]) if row["cond"].startswith("c") else 2
    groups = grid.cut_groups(dendropy.Tree.get(path=f"{d}/species.tre", schema="newick", rooting="force-rooted",
                                               preserve_underscores=True), c)
    seed = int(row["rep"])
    for m in todo:
        t = time.time()
        if m == "tri_fme":
            F, fb = triangle_fill(D)
            out["info"][m] = {"fallback_pairs": int(fb)}
            tre = fastme(F, taxa, f"{d}/tf.tri")
        elif m == "hyb":
            tre, fb = hyb(D, taxa, f"{d}/tf.hyb")
            out["info"][m] = {"calibrated_pairs": int(fb)}
        elif m == "xia":
            tre = xia(D, taxa, f"{d}/tf.xia")
        elif m in POS:
            tre, out["info"][m] = pos_fill(D, taxa, f"{d}/tf.{m}", *POS[m])
        elif m in BND:
            tre, out["info"][m] = bnd_method(m, D, taxa, d)
        elif m in ("ae_fme", "mf_fme"):
            F, info = bb_fill(D, m[:2], f"{d}/tf.{m[:2]}", seed)
            out["info"][m] = info
            tre = fastme(F, taxa, f"{d}/tf.{m[:2]}.fme") if F is not None else None
        else:
            raise ValueError(m)
        out["secs"][m] = round(time.time() - t, 2)
        out["trees"][m] = tre
        out["score"][m] = metrics.score(tre, f"{d}/species.tre", taxa, groups)
        json.dump(out, open(f"{d}/tf.json", "w"), indent=1)
    print(json.dumps({k: out.get(k) for k in ("ils", "rep", "cond")} |
                     {"nRF": {k: (v if v == "FAIL" else v["nRF"]) for k, v in out["score"].items()}}), flush=True)
    return out

def main():
    dataset, methods = sys.argv[1], sys.argv[2].split(",")
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    base, pat = PATTERNS[dataset]
    dirs = sorted(os.path.join(base, x) for x in os.listdir(base)
                  if re.match(pat, x) and os.path.exists(os.path.join(base, x, "row.json")))
    if dataset == "simphy":
        dirs = [x for x in dirs if 4 <= int(os.path.basename(x).split("_")[1]) <= 13]
    only = os.environ.get("TF_ONLY")  # smoke tests: comma list of run-dir names
    if only:
        dirs = [x for x in dirs if os.path.basename(x) in only.split(",")]
    print(len(dirs), "run dirs", flush=True)
    with Pool(workers) as pool:
        rows = pool.map(run_one, [(x, methods) for x in dirs])
    if not only:
        tag = os.environ.get("TF_TAG", "")  # new experiments write a new rows file (e.g. TF_TAG=_m1)
        json.dump(rows, open(f"{HERE}/results/full/tree_free_{dataset}{tag}.json", "w"), indent=1)

if __name__ == "__main__":
    main()
