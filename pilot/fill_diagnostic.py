"""Step 0 (2026-11-08): how good is each fill, cell by cell, on the missing cells?

Reference for a missing cell: the same replicate's *_full run (m.D.csv, every cell from the same gene trees) for
njm, simphy and astral2; the complete Skmer JC matrix for Columbicola (saturated cells, Skmer 5.0, are missing in
the reference too and are skipped). The internode matrices of a c run average pruned gene trees, so their scale is
smaller than the full run's (observed cells: c/full ~0.6-0.8). The main reference is therefore the full value mapped
to the c run's scale by an affine fit (full -> c) on the observed cells ("ref"); "raw" is the unmapped full value.
On Columbicola the observed cells equal the reference, so the map is the identity.

Fills (the matrix fed to the final FastME; for refills that is the .spr.csv, filled from the NNI tree):
  tri  triangle fill      tf.tri.csv        (Columbicola: runs/c*_*.tri.csv)
  cal  calibrated (calpy) m.calpy.spr.csv   (runs/c*_*.calpy.spr.csv)
  xia  Xia stand-in       tf.xia.spr.csv    (runs/c*_*.xia.spr.csv)
  hyb  hybrid             tf.hyb.spr.csv    (not run on Columbicola)
  bl   branch-length      ab.bl.spr.csv     (runs_variants/c*_*.blu.spr.csv)
  bl_clip, cal_clip: the bl / cal fill clipped into [L, U], a free preview of M1 at a fixed tree.

Bounds for a missing (u, v) over witnesses x (d_xu and d_xv observed): L = max_x |d_xu - d_xv|, U = min_x d_xu + d_xv.

  python fill_diagnostic.py [datasets]       default njm,simphy,astral2,columbicola
Writes results/full/fill_diagnostic.{json,md}.
"""
import json, os, random, re, sys
import numpy as np
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid, tree_free as tf

HERE = os.path.dirname(os.path.abspath(__file__))
RES = f"{HERE}/results/full"
COL = f"{HERE}/data/skims/columbicola"
FILLS = {"tri": "tf.tri.csv", "cal": "m.calpy.spr.csv", "xia": "tf.xia.spr.csv", "hyb": "tf.hyb.spr.csv",
         "bl": "ab.bl.spr.csv"}
COL_FILLS = {"tri": "runs/{p}.tri.csv", "cal": "runs/{p}.calpy.spr.csv", "xia": "runs/{p}.xia.spr.csv",
             "bl": "runs_variants/{p}.blu.spr.csv"}
ORDER = ["tri", "cal", "xia", "hyb", "bl", "bl_clip", "cal_clip"]
SUBSETS = ["all", "between", "within", "witness", "no_witness"]


def ranks(x):
    """Average ranks (ties share their mean rank)."""
    order = np.argsort(x, kind="mergesort")
    r = np.empty(len(x))
    r[order] = np.arange(len(x))
    _, inv, cnt = np.unique(x, return_inverse=True, return_counts=True)
    sums = np.bincount(inv, weights=r)
    return (sums / cnt)[inv]


def spearman(a, b):
    if len(a) < 3 or np.std(a) == 0 or np.std(b) == 0:
        return None
    return float(np.corrcoef(ranks(a), ranks(b))[0, 1])


def one_run(D, R, fills, groups, taxa):
    """Metrics for one masked matrix D with reference R and fills {name: matrix}."""
    n = len(D)
    iu, ju = np.triu_indices(n, 1)
    miss = np.isnan(D[iu, ju]) & ~np.isnan(R[iu, ju])
    obs = ~np.isnan(D[iu, ju]) & ~np.isnan(R[iu, ju])
    b, a = np.polyfit(R[iu, ju][obs], D[iu, ju][obs], 1)
    i, j = iu[miss], ju[miss]
    ref, raw = a + b * R[i, j], R[i, j]
    L, U, W = tf.bounds(D)
    Lm, Um, Wm = L[i, j], U[i, j], W[i, j]
    gid = {t: k for k, S in enumerate(groups) for t in S}
    gi = np.array([gid.get(taxa[x], -1) for x in range(n)])
    within = (gi[i] == gi[j]) & (gi[i] >= 0)
    masks = {"all": np.ones(len(i), bool), "between": ~within, "within": within,
             "witness": Wm > 0, "no_witness": Wm == 0}
    vals = {k: F[i, j] for k, F in fills.items()}
    for k in ("bl", "cal"):
        if k in vals:
            vals[k + "_clip"] = np.clip(vals[k], Lm, Um)
    out = {"n_missing": int(miss.sum()), "map": [round(float(a), 3), round(float(b), 3)],
           "frac": {s: round(float(m.mean()), 4) for s, m in masks.items()}, "fills": {}}
    for k, v in vals.items():
        out["fills"][k] = {}
        for s, m in masks.items():
            if m.sum() == 0:
                continue
            e = v[m] - ref[m]
            out["fills"][k][s] = {"rmse": float(np.sqrt(np.mean(e ** 2))), "mse_signed": float(np.mean(e)),
                                  "rel_signed": float(np.mean(e / np.maximum(ref[m], 1e-9))),
                                  "rho": spearman(v[m], ref[m]),
                                  "rmse_raw": float(np.sqrt(np.mean((v[m] - raw[m]) ** 2)))}
    w = Wm > 0
    if w.any():
        r, l, u = ref[w], Lm[w], Um[w]
        tol = 1e-9 * np.maximum(1, r)
        out["bounds"] = {"n": int(w.sum()), "inside": float(np.mean((r >= l - tol) & (r <= u + tol))),
                         "below_L": float(np.mean(r < l - tol)), "above_U": float(np.mean(r > u + tol)),
                         "inside_raw": float(np.mean((raw[w] >= l - tol) & (raw[w] <= u + tol))),
                         "rel_width_median": float(np.median((u - l) / np.maximum(r, 1e-9))),
                         # how far outside, relative to the reference, among the violations
                         "rel_excess_median": float(np.median(np.concatenate([(l - r)[r < l - tol], (r - u)[r > u + tol]]) /
                                                              np.concatenate([r[r < l - tol], r[r > u + tol]])))
                         if ((r < l - tol) | (r > u + tol)).any() else 0.0,
                         "ref_minus_U_median": float(np.median(r - u)), "ref_minus_L_median": float(np.median(r - l))}
    return out


def internode_runs(dataset):
    base, pat = tf.PATTERNS[dataset]
    for name in sorted(os.listdir(base)):
        if not re.match(pat, name) or name.endswith("_u2"):
            continue
        if dataset == "simphy" and not 4 <= int(name.split("_")[1]) <= 13:
            continue
        d = f"{base}/{name}"
        if not all(os.path.exists(f"{d}/{f}") for f in FILLS.values()):
            continue
        full = f"{base}/{name.split('_est_')[0]}_est_full"
        taxa = tf.read_taxa(d)
        assert tf.read_taxa(full) == taxa
        row = json.load(open(f"{d}/row.json"))
        c = int(row["cond"][1])
        groups = grid.cut_groups(dendropy.Tree.get(path=f"{d}/species.tre", schema="newick", rooting="force-rooted",
                                                   preserve_underscores=True), c)
        D, R = tf.read_csv(f"{d}/m.D.csv"), tf.read_csv(f"{full}/m.D.csv")
        fills = {k: tf.read_csv(f"{d}/{f}") for k, f in FILLS.items()}
        yield {"run": name, "cond": row["cond"]}, D, R, fills, groups, taxa


def columbicola_runs(scratch):
    sys.argv = [sys.argv[0], f"{COL}/skmer-dist-jc.txt",
                f"{HERE}/../downloads/realdata/columbicola/tree/Boyd.SystBiol.CorrectedData.15.Sep.16.nex",
                f"{HERE}/skims/columbicola_map.tsv", scratch]
    sys.path.insert(0, f"{HERE}/skims")
    import columbicola_masked as cm
    os.makedirs(scratch, exist_ok=True)
    R, taxa = cm.read_matrix(cm.MAT)
    R[R >= 5.0] = np.nan
    np.fill_diagonal(R, 0)
    stree, _ = cm.reference(taxa)
    for c in cm.CONDS:
        for rep in range(1, cm.REPS + 1):
            O, sets = cm.observed(stree, taxa, c, random.Random(rep * 1000 + c))
            p = f"c{c}_{rep}"
            D = tf.read_csv(f"{COL}/runs/{p}.D.csv")
            Dm = np.where(O, R, np.nan)
            np.fill_diagonal(Dm, 0)
            assert np.allclose(np.nan_to_num(D, nan=-1), np.nan_to_num(Dm, nan=-1), atol=1e-5), p
            fills = {k: tf.read_csv(f"{COL}/{f.format(p=p)}") for k, f in COL_FILLS.items()}
            yield {"run": p, "cond": f"c{c}"}, D, R, fills, sets, taxa


def mean(xs):
    xs = [x for x in xs if x is not None]
    return float(np.mean(xs)) if xs else None


def summarize(rows):
    """Mean over runs of each per-run metric."""
    s = {"runs": len(rows), "n_missing": mean([r["n_missing"] for r in rows]),
         "frac": {k: mean([r["frac"][k] for r in rows]) for k in SUBSETS}, "fills": {}}
    for f in ORDER:
        if not any(f in r["fills"] for r in rows):
            continue
        s["fills"][f] = {sub: {m: mean([r["fills"][f][sub][m] for r in rows if sub in r["fills"].get(f, {})])
                               for m in ("rmse", "mse_signed", "rel_signed", "rho", "rmse_raw")}
                         for sub in SUBSETS if any(sub in r["fills"].get(f, {}) for r in rows)}
    B = [r["bounds"] for r in rows if "bounds" in r]
    if B:
        s["bounds"] = {k: mean([b[k] for b in B]) for k in B[0]}
    return s


def fmt(x, p=3):
    return "-" if x is None else f"{x:.{p}f}"


def report(summ):
    md = ["# Step 0: cell-by-cell fill diagnostic on the missing cells", "",
          "Script `pilot/fill_diagnostic.py`. Reference = the full run's cell mapped to the c run's scale by an affine "
          "fit on the observed cells (Columbicola: the complete Skmer matrix, map = identity). Every number is the mean "
          "over runs of a per-run value. ρ = Spearman. Signed error = fill − reference (positive = overshoot). "
          "`*_clip` = that fill clipped into [L, U] at the same tree (a preview of M1 without re-running FastME).", ""]
    for ds, S in summ.items():
        tot = S["all"]
        md += [f"## {ds} ({tot['runs']} runs, {tot['n_missing']:.0f} missing cells per run; "
               f"between-group {tot['frac']['between']:.2f}, with a witness {tot['frac']['witness']:.2f})", ""]
        md += ["| fill | RMSE | RMSE raw | signed | rel. signed | ρ | RMSE between | RMSE within | RMSE witness | "
               "RMSE no witness | ρ between | signed no witness |", "|" + "---|" * 12]
        for f, F in tot["fills"].items():
            g = lambda sub, m: F.get(sub, {}).get(m)
            md.append(f"| {f} | {fmt(g('all', 'rmse'))} | {fmt(g('all', 'rmse_raw'))} | {fmt(g('all', 'mse_signed'), 2)} | "
                      f"{fmt(g('all', 'rel_signed'), 3)} | {fmt(g('all', 'rho'))} | {fmt(g('between', 'rmse'))} | "
                      f"{fmt(g('within', 'rmse'))} | {fmt(g('witness', 'rmse'))} | {fmt(g('no_witness', 'rmse'))} | "
                      f"{fmt(g('between', 'rho'))} | {fmt(g('no_witness', 'mse_signed'), 2)} |")
        md += ["", "RMSE by condition:", "", "| cond | " + " | ".join(tot["fills"]) + " |", "|" + "---|" * (len(tot["fills"]) + 1)]
        for cond, C in S.items():
            if cond == "all":
                continue
            md.append(f"| {cond} | " + " | ".join(fmt(C["fills"].get(f, {}).get("all", {}).get("rmse")) for f in tot["fills"]) + " |")
        b = tot.get("bounds")
        if b:
            md += ["", f"Bounds (pairs with a witness): reference inside [L, U] {b['inside']:.3f} "
                   f"(below L {b['below_L']:.3f}, above U {b['above_U']:.3f}); raw full value inside {b['inside_raw']:.3f}. "
                   f"Median (U − L)/ref {b['rel_width_median']:.2f}. Among violations, median distance outside / ref "
                   f"{b['rel_excess_median']:.3f}. Median ref − U {b['ref_minus_U_median']:.2f}, ref − L {b['ref_minus_L_median']:.2f}.", ""]
            md += ["| cond | inside | below L | above U | rel. width | rel. excess |", "|---|---|---|---|---|---|"]
            for cond, C in S.items():
                cb = C.get("bounds")
                if cb:
                    md.append(f"| {cond} | {cb['inside']:.3f} | {cb['below_L']:.3f} | {cb['above_U']:.3f} | "
                              f"{cb['rel_width_median']:.2f} | {cb['rel_excess_median']:.3f} |")
        md.append("")
    return "\n".join(md) + "\n"


def main():
    datasets = sys.argv[1].split(",") if len(sys.argv) > 1 else ["njm", "simphy", "astral2", "columbicola"]
    scratch = os.environ.get("FD_SCRATCH", f"{HERE}/logs/fill_diag_tmp")
    out, summ = {}, {}
    for ds in datasets:
        gen = columbicola_runs(scratch) if ds == "columbicola" else internode_runs(ds)
        rows = []
        for meta, D, R, fills, groups, taxa in gen:
            rows.append(meta | one_run(D, R, fills, groups, taxa))
            print(ds, meta["run"], json.dumps({k: round(v["all"]["rmse"], 3) for k, v in rows[-1]["fills"].items()}), flush=True)
        out[ds] = rows
        summ[ds] = {"all": summarize(rows)} | {c: summarize([r for r in rows if r["cond"] == c])
                                               for c in sorted({r["cond"] for r in rows})}
    tag = os.environ.get("FD_TAG", "")
    json.dump({"rows": out, "summary": summ}, open(f"{RES}/fill_diagnostic{tag}.json", "w"), indent=1)
    md = report(summ)
    open(f"{RES}/fill_diagnostic{tag}.md", "w").write(md)
    print(md)


if __name__ == "__main__":
    main()
