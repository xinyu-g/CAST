"""Starting-tree ablation for two-stage (twostage_ablation.py): does H3's gain need calibrated fill-in as the start?

Differences are first minus second (negative = first has lower error) over runs where both returned a tree, with
95% bootstrap intervals (analyze.boot_ci). "two:X" is Asteroid started from tree X, "start:X" is X itself; ASTRAL-III,
Asteroid (no start) and the original two-stage come from each run dir's row.json, so matrices and seeds are shared.

  python analyze_ablation.py [nRF|nQD]  ->  results/full/twostage_ablation_<metric>.{md,json}
"""
import json, os, sys
import numpy as np
from analyze_full import summarize, fmt, by
HERE = os.path.dirname(os.path.realpath(__file__))
RES = f"{HERE}/results/full"
METRIC = sys.argv[1] if len(sys.argv) > 1 else "nRF"
FIX = os.environ.get("FIX") == "1"
TAG = "_fix" if FIX else ""
STARTS = ["calfill", "calpy", "tri", "xia", "hyb", "bionjs", "bl", "upgma", "random"]
NAMES = {"calfill": "calibrated fill-in", "calpy": "calibrated ASTRID-2 (Python)", "tri": "triangle fill + FastME",
         "xia": "Xia stand-in", "bionjs": "BioNJ*", "bl": "branch-length fill", "hyb": "hybrid fill", "upgma": "UPGMA*", "random": "random tree"}
DATASETS = ("njm", "simphy", "astral2")


def load():
    rows = []
    for ds in DATASETS:
        fixed = FIX and ds != "simphy"  # FIX=1: fixed-matrix rows for NJMerge and ASTRAL-II
        p = f"{RES}/twostage_ablation_{ds}{'_fix' if fixed else ''}.json"
        if not os.path.exists(p):
            continue
        for r in json.load(open(p)):
            name = f"{r['ils']}_{r['rep']}_{r['gt']}_{r['cond']}"
            old = json.load(open(f"{HERE}/data/full/{ds}/{name}/row.json"))["score"]
            r["all"] = {f"two:{s}": v for s, v in r["two"].items()} | {f"start:{s}": v for s, v in r["start"].items()} | \
                       {m: old.get(m) for m in ("astral", "asteroid", "twostage")}
            if fixed:  # row.json's twostage started from the buggy-matrix calfill tree
                r["all"]["twostage"] = r["two"].get("calfill")
            r["dataset"] = ds
            rows.append(r)
    return rows


def err(r, m):
    v = r["all"].get(m)
    return None if v in (None, "FAIL") else v[METRIC]


def compare(rows, a, b, md, out):
    md += ["", f"## {a} − {b}", "", "| subset | difference [95% CI] | better / tie / worse |", "|---|---|---|"]
    res = {}
    groups = {"all": rows} | by(rows, lambda r: r["dataset"]) | \
             {f"{ds} {c}": g for (ds, c), g in by(rows, lambda r: (r["dataset"], r["cond"])).items()}
    for k, g in groups.items():
        s = summarize([None if err(r, a) is None or err(r, b) is None else err(r, a) - err(r, b) for r in g])
        res[k] = s
        if s:
            md.append(f"| {k} | {fmt(s)} | {s['better']} / {s['tie']} / {s['worse']} |")
    out[f"{a} - {b}"] = res


def main():
    rows = load()
    md, out = [f"# Two-stage starting-tree ablation ({METRIC}); first − second, negative = first better", ""], {}
    cols = ["astral", "asteroid"] + [f"two:{s}" for s in STARTS]
    md += ["## Mean error of two-stage by start (failures in parentheses)", "",
           "| dataset | cond | n | ASTRAL | Asteroid | " + " | ".join(STARTS) + " |", "|" + "---|" * (5 + len(STARTS))]
    for (ds, cond), g in by(rows, lambda r: (r["dataset"], r["cond"])).items():
        cells = []
        for m in cols:
            v = [err(r, m) for r in g]
            ok = [x for x in v if x is not None]
            cells.append(("-" if not ok else f"{np.mean(ok):.3f}") + (f" ({len(v) - len(ok)})" if len(v) > len(ok) else ""))
        md.append(f"| {ds} | {cond} | {len(g)} | " + " | ".join(cells) + " |")
    md += ["", "## Mean error of the starting trees themselves", "",
           "| dataset | cond | " + " | ".join(STARTS) + " |", "|" + "---|" * (2 + len(STARTS))]
    for (ds, cond), g in by(rows, lambda r: (r["dataset"], r["cond"])).items():
        cells = []
        for s in STARTS:
            ok = [x for x in (err(r, f"start:{s}") for r in g) if x is not None]
            cells.append("-" if not ok else f"{np.mean(ok):.3f}")
        md.append(f"| {ds} | {cond} | " + " | ".join(cells) + " |")
    # The calfill rerun must reproduce the original two-stage tree; anything else is Asteroid noise.
    rep = [err(r, "two:calfill") - err(r, "twostage") for r in rows
           if err(r, "two:calfill") is not None and err(r, "twostage") is not None]
    md += ["", f"Rerun check: two:calfill equals the original two-stage in {sum(x == 0 for x in rep)} of {len(rep)} runs "
           f"(max |difference| {max(map(abs, rep), default=0):.3f})."]
    for s in STARTS[1:]:
        compare(rows, f"two:{s}", "two:calfill", md, out)
    for s in STARTS:
        compare(rows, f"two:{s}", "astral", md, out)
    for s in STARTS:
        compare(rows, f"two:{s}", f"start:{s}", md, out)
    # Does a better start give a better two-stage tree? Spearman over all (run, start) pairs, per dataset.
    md += ["", "## Start error vs two-stage error (Spearman ρ over runs × starts, random excluded)", ""]
    for ds, g in by(rows, lambda r: r["dataset"]).items():
        xs, ys = [], []
        for r in g:
            for s in STARTS[:-1]:
                if err(r, f"start:{s}") is not None and err(r, f"two:{s}") is not None:
                    xs.append(err(r, f"start:{s}")); ys.append(err(r, f"two:{s}"))
        rk = lambda v: np.argsort(np.argsort(v))
        rho = float(np.corrcoef(rk(xs), rk(ys))[0, 1]) if len(xs) > 2 else float("nan")
        md.append(f"- {ds}: ρ = {rho:.2f} (n = {len(xs)})")
        out[f"spearman {ds}"] = rho
    open(f"{RES}/twostage_ablation_{METRIC}{TAG}.md", "w").write("\n".join(md) + "\n")
    json.dump(out, open(f"{RES}/twostage_ablation_{METRIC}{TAG}.json", "w"), indent=1)
    print("\n".join(md))


if __name__ == "__main__":
    main()
