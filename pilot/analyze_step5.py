"""Summarize step 5 (extended experiments) by question.

Rows: results/full/{njm,nute,onekp,simphy}.json, with extras.py's methods merged into each run's scores and the
SimPhy concatenation trees (concat_full.py) merged into the SimPhy runs of both gene-tree kinds. Paired differences
and intervals as in analyze_full.py (first minus second; negative = first method has lower error).

  python analyze_step5.py [metric: nRF or nQD]

Writes results/full/step5_<metric>.md and results/full/step5_<metric>.json.
"""
import collections, json, os, sys
import numpy as np
import analyze_full as af
from analyze_full import NAMES, by, err, fmt, summarize, table

RES, METRIC = af.RES, af.METRIC
EXTRA = ["tqmc", "q_full", "q_part", "sdm_mvrs", "sdm_bionjs", "add_fme", "mvrs_d2", "mvrs_emp"]
CONCAT = ["concat_fasttree", "concat_iqtree"]
NAMES.update({"tqmc": "TREE-QMC", "q_full": "Quartet method (full)", "q_part": "Quartet method (partial)",
              "sdm_mvrs": "SDM + MVR*", "sdm_bionjs": "SDM + BioNJ*", "add_fme": "Four-point + FastME",
              "mvrs_d2": "MVR* (D²/N)", "mvrs_emp": "MVR* (empirical var)",
              "concat_fasttree": "Concatenation (FastTree)", "concat_iqtree": "Concatenation (IQ-TREE 2)"})
MAIN = ["astral", "asteroid", "twostage", "calfill", "calpy", "astrid2p", "bionjs"]
CONTROLS = ["uniform40", "nute55", "nute95", "morel40", "u2"]
# simphy_full.CONDS (not imported: onekp.py, which it imports, reads argv[1] as a path)
CONDS = ["full"] + [f"c{c}_b{b}" for c in (2, 4, 8) for b in (0, 0.3, 0.6)] + \
        [f"c{c}_b0_o{o}" for c in (4, 8) for o in (0.02, 0.05, 0.1)] + CONTROLS

def key(r):
    return tuple(r.get(k) for k in ("ils", "rep", "gt", "cond"))

def load():
    rows = []
    for ds in ("njm", "nute", "onekp", "simphy"):
        p = f"{RES}/{ds}.json"
        if not os.path.exists(p):
            continue
        R = json.load(open(p))
        ex = f"{RES}/extras_{ds}.json"
        extra = {key(x): x for x in json.load(open(ex))} if os.path.exists(ex) else {}
        for r in R:
            if "excluded" in r:
                continue
            r["dataset"] = ds
            x = extra.get(key(r))
            if x:
                target = r.setdefault("self", {}) if ds == "onekp" else r["score"]
                target.update(x["self"] if ds == "onekp" else x["score"])
            rows.append(r)
    for method in ("fasttree", "iqtree"):
        p = f"{RES}/simphy_concat_{method}.json"
        if os.path.exists(p):
            cc = {(x["ils"], x["rep"], x["cond"]): x["score"] for x in json.load(open(p))}
            for r in rows:
                if r["dataset"] == "simphy" and (r["ils"], r["rep"], r["cond"]) in cc:
                    r["score"][f"concat_{method}"] = cc[(r["ils"], r["rep"], r["cond"])]
    return rows

def diff(r, a, b, sc=None):
    sc = sc or af.score_of(r)
    x, y = err(sc, a), err(sc, b)
    return None if x is None or y is None else x - y

def main():
    rows = load()
    md, out = [f"# Step 5 extended experiments: {METRIC}\n",
               f"{len(rows)} runs: " + ", ".join(f"{k} {v}" for k, v in collections.Counter(r['dataset'] for r in rows).items())], {}
    sim = [r for r in rows if r["dataset"] == "simphy"]
    conds = [c for c in CONDS if any(r["cond"] == c for r in sim)]
    methods = [m for m in MAIN + EXTRA + CONCAT if any(err(r["score"], m) is not None for r in sim)]

    # 1. SimPhy error by condition
    lines = []
    for c in conds:
        R = [r for r in sim if r["cond"] == c]
        cell = lambda m: (lambda v, f: "-" if not v else f"{np.mean(v):.3f}" + (f" ({f}F)" if f else ""))(
            [err(r["score"], m) for r in R if err(r["score"], m) is not None],
            sum(r["score"].get(m) == "FAIL" for r in R))
        lines.append([c, len(R), f"{np.mean([r['missing_frac'] for r in R]):.2f}"] + [cell(m) for m in methods])
    table(md, "SimPhy: mean error by condition (both ILS levels and gene-tree kinds; F = failures)",
          ["Cond", "n", "Missing"] + [NAMES[m] for m in methods], lines)

    # 2. H1a on SimPhy: loss against the unpruned data, and the masks
    md.append("\n## H1a on SimPhy\n")
    reps = by(sim, lambda r: (r["ils"], r["rep"], r["gt"]))
    lines, res = [], {}
    for c in conds:
        if c == "full":
            continue
        for m in ("astral", "twostage", "calfill", "astrid2p", "asteroid"):
            d = []
            for R in reps.values():
                cc = {r["cond"]: r for r in R}
                if c in cc and "full" in cc:
                    x, y = err(cc[c]["score"], m), err(cc["full"]["score"], m)
                    d.append(None if x is None or y is None else x - y)
            res[f"{c}|{m}"] = p = summarize(d)
            lines.append([c, NAMES[m], fmt(p)])
    table(md, "Error minus the unpruned error, same replicate", ["Cond", "Method", "Mean diff [95% CI]"], lines)
    lines = []
    for c in [c for c in conds if c.startswith("c")]:
        R = [r for r in sim if r["cond"] == c and "masked" in r]
        for lvl in ("25", "50"):
            for m in ("calpy", "bionjs"):
                d = [(lambda x, y: None if x is None or y is None else x - y)(
                    err(r["masked"].get(f"between{lvl}", {}).get("score", {}), m),
                    err(r["masked"].get(f"uniform{lvl}", {}).get("score", {}), m)) for r in R]
                res[f"mask|{c}|{lvl}|{m}"] = p = summarize(d)
                lines.append([c, f"{lvl}%", NAMES[m], fmt(p)])
    table(md, "Between-group minus uniform mask, same number of masked entries", ["Cond", "Level", "Method", "Mean diff [95% CI]"], lines)
    out["H1a"] = res

    # 3. H1b on SimPhy: change in the ASTRID gap from the unpruned data, incl. the complete-matrix controls
    md.append("\n## H1b on SimPhy\n")
    lines, res = [], {}
    for other in ("astral", "asteroid"):
        for c in conds:
            if c == "full":
                continue
            d = []
            for R in reps.values():
                cc = {r["cond"]: r for r in R}
                if c in cc and "full" in cc:
                    g1, g0 = diff(cc[c], "astrid2p", other, cc[c]["score"]), diff(cc["full"], "astrid2p", other, cc["full"]["score"])
                    d.append(None if g1 is None or g0 is None else g1 - g0)
            res[f"{other}|{c}"] = p = summarize(d)
            lines.append([f"ASTRID − {NAMES[other]}", c, "complete" if c in CONTROLS else "incomplete", fmt(p)])
    table(md, "Change in the ASTRID gap, condition minus unpruned (ASTRID = fixed ASTRID-2)",
          ["Gap", "Cond", "Matrix", "Mean diff [95% CI]"], lines)
    lines = []
    for c in [c for c in conds if c.startswith("c")]:
        R = [r for r in sim if r["cond"] == c and "score_counterfactual" in r]
        for m in ("bionjs", "calfill"):
            d = [(lambda x, y: None if x is None or y is None else x - y)(err(r["score"], m), err(r["score_counterfactual"], m)) for r in R]
            res[f"cf|{c}|{m}"] = p = summarize(d)
            lines.append([c, NAMES[m], fmt(p)])
    table(md, "Pruned minus counterfactual matrix", ["Cond", "Method", "Mean diff [95% CI]"], lines)
    out["H1b"] = res

    # 4. Old H3: does completion beat Asteroid when the studies are poorly connected? By c, b and o.
    md.append("\n## Old H3: connectivity (c, backbone b, locus sharing o)\n")
    lines, res = [], {}
    comps = [("calfill", "asteroid"), ("twostage", "asteroid"), ("calfill", "astral"), ("twostage", "astral")]
    for a, b in comps:
        for c in [c for c in conds if c.startswith("c")]:
            res[f"{a}-{b}|{c}"] = p = summarize([diff(r, a, b) for r in sim if r["cond"] == c])
            lines.append([f"{NAMES[a]} − {NAMES[b]}", c, fmt(p)])
    table(md, "Paired differences by study-combination condition", ["Comparison", "Cond", "Mean diff [95% CI]"], lines)
    out["old_H3"] = res

    # 5. Current H2 and H3 on SimPhy, by condition
    md.append("\n## H2 and H3 on SimPhy\n")
    lines, res = [], {}
    study = [r for r in sim if r["cond"].startswith("c")]
    for a, b in af.H2 + af.H3:
        res[f"{a}-{b}|all"] = p = summarize([diff(r, a, b) for r in study])
        lines.append([f"{NAMES[a]} − {NAMES[b]}", "all", fmt(p)])
        for ils, R in by(study, lambda r: r["ils"]).items():
            res[f"{a}-{b}|{ils}"] = p = summarize([diff(r, a, b) for r in R])
            lines.append([f"{NAMES[a]} − {NAMES[b]}", ils, fmt(p)])
    table(md, "Paired differences on SimPhy study-combination data", ["Comparison", "Subset", "Mean diff [95% CI]"], lines)
    out["H2_H3"] = res

    # 6. Extra methods on every dataset (study-combination runs)
    md.append("\n## Extra methods\n")
    lines, res = [], {}
    for ds, R in by([r for r in rows if r["cond"].startswith("c")], lambda r: r["dataset"]).items():
        for m in EXTRA:
            sc = [af.score_of(r).get(m) for r in R]
            if all(v is None for v in sc):
                continue
            fails = sum(v == "FAIL" for v in sc)
            vals = [err(af.score_of(r), m) for r in R]
            vals = [v for v in vals if v is not None]
            for ref in ("calfill", "twostage", "astral"):
                res[f"{ds}|{m}-{ref}"] = p = summarize([diff(r, m, ref) for r in R])
                lines.append([ds, NAMES[m], f"{np.mean(vals):.3f}" if vals else "-", f"{fails}/{len(R)}", NAMES[ref], fmt(p)])
    table(md, "Extra methods on study-combination data: mean error, failures, and paired difference to a reference",
          ["Dataset", "Method", "Mean", "Failures", "Minus", "Mean diff [95% CI]"], lines)
    out["extras"] = res

    # 7. Concatenation on SimPhy
    md.append("\n## Concatenation on SimPhy\n")
    lines, res = [], {}
    for cm in CONCAT:
        for c in conds:
            R = [r for r in sim if r["cond"] == c and r["gt"] == "est"]
            for ref in ("astral", "twostage"):
                p = summarize([diff(r, cm, ref) for r in R])
                if p:
                    res[f"{cm}-{ref}|{c}"] = p
                    lines.append([NAMES[cm], c, f"{NAMES[ref]} (estimated gene trees)", fmt(p)])
        # IQ-TREE covers rep 4 only (2 runs per condition), so also pool over conditions
        est = [r for r in sim if r["gt"] == "est"]
        for subset, R in (("all study-combination", [r for r in est if r["cond"].startswith("c")]), ("all", est)):
            for ref in ("astral", "twostage") + (("concat_fasttree",) if cm == "concat_iqtree" else ()):
                p = summarize([diff(r, cm, ref) for r in R])
                if p:
                    res[f"{cm}-{ref}|{subset}"] = p
                    lines.append([NAMES[cm], subset, NAMES[ref], fmt(p)])
    table(md, "Concatenation minus summary methods, same replicate and condition", ["Method", "Cond", "Minus", "Mean diff [95% CI]"], lines)
    out["concat"] = res

    open(f"{RES}/step5_{METRIC}.md", "w").write("\n".join(md) + "\n")
    json.dump(out, open(f"{RES}/step5_{METRIC}.json", "w"), indent=1)
    print("\n".join(md))

if __name__ == "__main__":
    main()
