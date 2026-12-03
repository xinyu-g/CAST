"""Paired comparisons of calibrated fill-in and two-stage against the tree-free baselines (tree_free.py).

Differences are first minus second (negative = first method has lower error) over runs where both returned a
tree, with 95% bootstrap intervals (analyze.boot_ci); failures are counted separately. Existing methods' scores
come from each run dir's row.json, the baselines' from tf.json, so the matrices and seeds are the same.

  python analyze_tree_free.py [nRF|nQD]  ->  results/full/tree_free_v2_<metric>.{md,json} (v2 adds hyb and astral2; step-2 summaries kept)
"""
import json, os, sys
from analyze_full import summarize, fmt, by
HERE = os.path.dirname(os.path.realpath(__file__))
RES = f"{HERE}/results/full"
METRIC = sys.argv[1] if len(sys.argv) > 1 else "nRF"
BASE = ["tri_fme", "xia", "hyb", "ae_fme", "mf_fme"]
OLD = ["calfill", "calpy", "twostage", "astral", "astrid2p", "bionjs"]
PAIRS = [("calfill", "tri_fme"), ("calfill", "xia"), ("calfill", "ae_fme"), ("calfill", "mf_fme"),
         ("calpy", "xia"), ("calpy", "tri_fme"), ("calpy", "ae_fme"),
         ("twostage", "ae_fme"), ("twostage", "tri_fme"), ("tri_fme", "astrid2p"), ("ae_fme", "tri_fme"),
         ("hyb", "tri_fme"), ("hyb", "calpy"), ("hyb", "calfill"), ("hyb", "xia")]
NAMES = {"tri_fme": "Triangle fill + FastME", "xia": "Xia stand-in (a=0, b=1)", "hyb": "Hybrid fill (triangle + calibrated)", "ae_fme": "B&B AE + FastME",
         "mf_fme": "B&B MF + FastME", "calfill": "Calibrated fill-in", "calpy": "Calibrated ASTRID-2 (Python)",
         "twostage": "Two-stage", "astral": "ASTRAL-III", "astrid2p": "ASTRID-2 fixed", "bionjs": "BioNJ*"}

# FIX=1: NJMerge and ASTRAL-II rows from the fixed-matrix rerun. There calfill, calpy,
# bionjs and twostage come from twostage_ablation_<ds>_fix.json (start trees and Asteroid from calfill), because
# row.json holds their buggy-matrix scores; astral and astrid2p read the gene trees and stay valid.
FIX = os.environ.get("FIX") == "1"
TAG = "_fix" if FIX else ""

def load():
    rows = []
    for ds in ("njm", "simphy", "astral2"):
        base = f"{HERE}/data/full/{ds}"
        fixed = FIX and ds != "simphy"
        p = f"{RES}/tree_free_{ds}{'_fix' if fixed else ''}.json"
        if not os.path.exists(p):
            continue
        abl = {}
        if fixed:
            abl = {(a["ils"], a["rep"], a["cond"]): a for a in json.load(open(f"{RES}/twostage_ablation_{ds}_fix.json"))}
        for r in json.load(open(p)):
            name = f"{r['ils']}_{r['rep']}_{r['gt']}_{r['cond']}"
            old = json.load(open(f"{base}/{name}/row.json"))["score"]
            r["all"] = {m: old.get(m) for m in OLD} | r["score"]
            if fixed:
                a = abl[(r["ils"], r["rep"], r["cond"])]
                r["all"] |= {m: a["start"].get(m) for m in ("calfill", "calpy", "bionjs")} | {"twostage": a["two"].get("calfill")}
            r["dataset"] = ds
            rows.append(r)
    return rows

def err(r, m):
    v = r["all"].get(m)
    return None if v in (None, "FAIL") else v[METRIC]

def main():
    rows = load()
    md, out = [f"# Tree-free baselines ({METRIC}); first − second, negative = first better", ""], {}
    present = [m for m in BASE if any(m in r["score"] for r in rows)]
    md += ["## Mean error and failures", "", "| dataset | cond | n | " + " | ".join(NAMES[m] for m in OLD[:4] + present) + " |",
           "|" + "---|" * (3 + 4 + len(present))]
    for (ds, cond), g in by(rows, lambda r: (r["dataset"], r["cond"])).items():
        cells = []
        for m in OLD[:4] + present:
            v = [err(r, m) for r in g if m in r["all"]]
            ok = [x for x in v if x is not None]
            fails = len(v) - len(ok)
            cells.append(("-" if not ok else f"{sum(ok) / len(ok):.3f}") + (f" ({fails} fail)" if fails else ""))
        md.append(f"| {ds} | {cond} | {len(g)} | " + " | ".join(cells) + " |")
    for a, b in PAIRS:
        if a not in present + OLD or b not in present + OLD or not any(b in r["all"] or a in r["all"] for r in rows):
            continue
        if not all(m in OLD or m in present for m in (a, b)):
            continue
        md += ["", f"## {NAMES[a]} − {NAMES[b]}", "", "| subset | difference [95% CI] | better / tie / worse |", "|---|---|---|"]
        res = {}
        groups = {"all": rows} | {ds: g for ds, g in by(rows, lambda r: r["dataset"]).items()} | \
                 {f"{ds} {c}": g for (ds, c), g in by(rows, lambda r: (r["dataset"], r["cond"])).items()}
        for k, g in groups.items():
            d = [None if err(r, a) is None or err(r, b) is None else err(r, a) - err(r, b) for r in g]
            s = summarize(d)
            res[k] = s
            if s:
                md.append(f"| {k} | {fmt(s)} | {s['better']} / {s['tie']} / {s['worse']} |")
        out[f"{a}-{b}"] = res
    tri = [r["info"].get("tri_fme", {}).get("fallback_pairs") for r in rows if "tri_fme" in r.get("info", {})]
    if tri:
        md += ["", f"Triangle fill fell back to 2·max(observed) on a median of {sorted(tri)[len(tri) // 2]} pairs "
               f"per matrix (max {max(tri)})."]
    open(f"{RES}/tree_free_v2_{METRIC}{TAG}.md", "w").write("\n".join(md) + "\n")
    json.dump(out, open(f"{RES}/tree_free_v2_{METRIC}{TAG}.json", "w"), indent=1)
    print("\n".join(md))

if __name__ == "__main__":
    main()
