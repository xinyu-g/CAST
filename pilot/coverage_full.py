"""Step 5, old H2: does per-edge quartet coverage predict edge recovery better than matrix density alone?

coverage_h2.py on the SimPhy runs of simphy_full.py (evaluation replicates, study-combination conditions, both
gene-tree kinds), with the full-pipeline methods and extras.py's methods. Coverage is computed from each run's
matrix (m.D.csv); models and cross-validation are those of coverage_h2.py, plus missing fraction in place of density.
Writes results/full/coverage_edges.json and results/full/h2_coverage.md.

  python coverage_full.py 4-13      (the argument is only there because onekp.py reads argv[1] on import)
"""
import glob, json, os, sys, zlib
from multiprocessing import Pool
import numpy as np
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import coverage_h2 as ch, metrics, simphy_full as sf

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = f"{HERE}/data/full/simphy"
METHODS = ["astral", "asteroid", "twostage", "calfill", "astrid2p", "astrid2cal", "bionjs", "tqmc", "q_part"]
TREE = {"calfill": "m.calfill.fillfme.tre", "asteroid": "m.asteroid.bestTree.newick",
        "twostage": "m.twostage.bestTree.newick", "tqmc": "x.tqmc.tre", "q_part": "x.q_part.tre"}

def run_one(d):
    r = json.load(open(f"{d}/row.json"))
    lines = list(open(f"{d}/m.D.csv"))
    taxa = lines[0].strip().split(",")[1:]
    D = np.array([[np.nan if x == "NA" else float(x) for x in l.strip().split(",")[1:]] for l in lines[1:]])
    idx = {t: i for i, t in enumerate(taxa)}
    # species.tre has no branch lengths; use the SimPhy tree for edge lengths
    lengths = sf.species(r["ils"], r["rep"])
    observed = ~np.isnan(D)
    every = frozenset(range(len(taxa)))
    est = {}
    for m in METHODS:
        f = f"{d}/{TREE.get(m, f'm.{m}.tre')}"
        est[m] = ch.bipartitions(f, idx) if metrics.ok(f) else None
    rng = np.random.default_rng(zlib.crc32(f"{r['ils']}-{r['rep']}-{r['cond']}-{r['gt']}".encode()))
    rows = []
    for leafset, length, groups in ch.edges_with_sides(lengths, idx):
        key = min(frozenset(leafset), every - frozenset(leafset), key=lambda x: (len(x), sorted(x)))
        cov, covp = ch.coverage(groups, observed, rng)
        rows.append({k: r[k] for k in ("ils", "rep", "cond", "gt", "c", "b", "o")} |
                    {"missing_frac": r["missing_frac"], "length": length, "cov": cov, "cov_plus": covp,
                     **{f"rec_{k}": (None if v is None else int(key in v)) for k, v in est.items()}})
    return rows

def main():
    dirs = sorted(d for d in glob.glob(f"{ROOT}/*_c*") if os.path.exists(f"{d}/row.json"))
    with Pool(4) as pool:
        rows = [x for rs in pool.map(run_one, dirs) for x in rs]
    json.dump(rows, open(f"{HERE}/results/full/coverage_edges.json", "w"))
    lines = [f"# Old H2: coverage vs density ({len(rows)} edges from {len(dirs)} SimPhy runs)\n",
             "| Method | Edges | Recovered | CV deviance: base | + log cov | + log cov+ | Coef log cov (full fit) |",
             "|---|---|---|---|---|---|---|"]
    for m in METHODS:
        R = [x for x in rows if x[f"rec_{m}"] is not None]
        if not R:
            continue
        y = np.array([x[f"rec_{m}"] for x in R], dtype=float)
        base = np.column_stack([np.ones(len(R)), [1 - x["missing_frac"] for x in R], [x["ils"] == "high" for x in R],
                                [x["gt"] == "est" for x in R], np.log([max(x["length"], 1.0) for x in R])]).astype(float)
        base[:, 1:] = (base[:, 1:] - base[:, 1:].mean(0)) / (base[:, 1:].std(0) + 1e-12)
        z = lambda v: (v - v.mean()) / (v.std() + 1e-12)
        lc = z(np.log(np.array([x["cov"] for x in R]) + 1e-3))
        lcp = z(np.log(np.array([x["cov_plus"] for x in R]) + 1e-3))
        groups = [(x["ils"], x["rep"], x["cond"], x["gt"]) for x in R]
        d0 = ch.cv_deviance(base, y, groups)
        d1 = ch.cv_deviance(np.column_stack([base, lc]), y, groups)
        d2 = ch.cv_deviance(np.column_stack([base, lcp]), y, groups)
        coef = ch.logistic(np.column_stack([base, lc]), y)[-1]
        lines.append(f"| {m} | {len(R)} | {y.mean():.3f} | {d0:.1f} | {d1:.1f} | {d2:.1f} | {coef:+.3f} |")
    lines += ["\n| cov bin | Edges | " + " | ".join(METHODS) + " |", "|---|---|" + "---|" * len(METHODS)]
    bins = [0, 1e-9, 0.01, 0.05, 0.2, 0.5, 1.01]
    for lo, hi in zip(bins[:-1], bins[1:]):
        B = [x for x in rows if lo <= x["cov"] < hi]
        if B:
            f = lambda m: np.mean([x[f"rec_{m}"] for x in B if x[f"rec_{m}"] is not None] or [np.nan])
            lines.append(f"| [{lo:g}, {hi:g}) | {len(B)} | " + " | ".join(f"{f(m):.3f}" for m in METHODS) + " |")
    open(f"{HERE}/results/full/h2_coverage.md", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))

if __name__ == "__main__":
    main()
