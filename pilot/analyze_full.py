"""Summarize the full experiments (results/full/*.json) by hypothesis.

Paired differences are first method minus second (negative = first method has lower error), over runs where
both methods returned a tree, with 95% bootstrap intervals; failures are counted separately. Simulated data
use error against the true tree; 1KP uses each method's distance to its own full-data tree ("self").

  python analyze_full.py [metric: nRF or nQD]

Writes results/full/summary_<metric>.md and results/full/summary_<metric>.json.
"""
import collections, glob, json, os, sys
import numpy as np
from analyze import boot_ci

HERE = os.path.dirname(os.path.abspath(__file__))
RES = f"{HERE}/results/full"
METRIC = sys.argv[1] if len(sys.argv) > 1 else "nRF"
METHODS = ["astral", "asteroid", "twostage", "calfill", "calpy", "astrid2cal", "astrid2p", "astrid2", "bionjs", "njs", "mvrs"]
NAMES = {"astral": "ASTRAL-III", "asteroid": "Asteroid", "twostage": "Two-stage", "calfill": "Calibrated fill-in",
         "calpy": "Calibrated ASTRID-2 (Python)", "astrid2cal": "ASTRID-2 fixed + calibrated", "astrid2p": "ASTRID-2 fixed",
         "astrid2": "ASTRID-2 released", "bionjs": "BioNJ*", "njs": "NJ*", "mvrs": "MVR*", "fastme": "FastME"}
H2 = [("calfill", "astrid2p"), ("astrid2cal", "astrid2p"), ("calfill", "njs"), ("calfill", "bionjs"), ("calfill", "mvrs")]
H3 = [("twostage", "calfill"), ("twostage", "asteroid"), ("twostage", "njs"), ("twostage", "bionjs"),
      ("twostage", "mvrs"), ("twostage", "astral")]
MATRIX = ["njs", "bionjs", "mvrs", "calpy"]

def err(sc, m, self_scores=None):
    """Error of method m from a score dict (or the 1KP self dict); None on failure or absence."""
    v = (self_scores if self_scores is not None else sc).get(m)
    return None if v in (None, "FAIL") else v[METRIC]

def summarize(d):
    d = [x for x in d if x is not None]
    if len(d) < 3:
        return None
    lo, hi = boot_ci(d)
    return {"n": len(d), "mean": float(np.mean(d)), "ci": [float(lo), float(hi)],
            "better": sum(x < 0 for x in d), "tie": sum(x == 0 for x in d), "worse": sum(x > 0 for x in d)}

def fmt(p):
    return "-" if p is None else f"{p['mean']:+.3f} [{p['ci'][0]:+.3f}, {p['ci'][1]:+.3f}] (n={p['n']})"

def load():
    rows = []
    for name in ("njm", "nute", "onekp"):
        p = f"{RES}/{name}.json"
        if os.path.exists(p):
            for r in json.load(open(p)):
                r["dataset"] = name
                rows.append(r)
    return rows

def score_of(r):
    """The score dict used as error: self scores for 1KP, scores against the true tree otherwise."""
    return r.get("self", {}) if r["dataset"] == "onekp" else r.get("score", {})

def pair_diffs(rows, a, b):
    out = []
    for r in rows:
        x, y = err(score_of(r), a), err(score_of(r), b)
        out.append(None if x is None or y is None else x - y)
    return out

def by(rows, key):
    g = collections.defaultdict(list)
    for r in rows:
        g[key(r)].append(r)
    return dict(sorted(g.items()))

def table(md, title, header, lines):
    md += [f"\n### {title}\n", "| " + " | ".join(header) + " |", "|" + "---|" * len(header)] + \
          ["| " + " | ".join(map(str, l)) + " |" for l in lines]

def main():
    rows = load()
    excluded = [r for r in rows if "excluded" in r]
    rows = [r for r in rows if "excluded" not in r]
    study = [r for r in rows if r["cond"].startswith("c")]
    out, md = {}, [f"# Full experiments: {METRIC}\n",
                   f"{len(rows)} runs ({', '.join(f'{k}: {len(v)}' for k, v in by(rows, lambda r: r['dataset']).items())}); "
                   f"{len(excluded)} excluded for too few groups."]

    # Mean error, failures and missing fraction by dataset and condition
    lines = []
    for (ds, cond), R in by(rows, lambda r: (r["dataset"], r["cond"])).items():
        cells = []
        for m in METHODS:
            v = [err(score_of(r), m) for r in R if m in score_of(r)]
            ok = [x for x in v if x is not None]
            cells.append((f"{np.mean(ok):.3f}" if ok else "-") + (f" ({len(v) - len(ok)}F)" if len(v) > len(ok) else ""))
        lines.append([ds, cond, len(R), f"{np.mean([r['missing_frac'] for r in R]):.2f}"] + cells)
    table(md, "Mean error by dataset and condition (F = failures)", ["Dataset", "Cond", "n", "Missing"] + [NAMES[m] for m in METHODS], lines)

    # H1a: masking (masked minus unmasked, same method), by mask and c
    md.append("\n## H1a: matrix incompleteness\n")
    h1a = {}
    lines = []
    for (ds, cond), R in by([r for r in study if "masked" in r], lambda r: (r["dataset"], r["cond"])).items():
        for mask in sorted(R[0]["masked"]):
            for m in MATRIX:
                d = []
                for r in R:
                    base = r["self"].get(m) if ds == "onekp" else r["score"].get(m)
                    after = r["masked"][mask]["self" if ds == "onekp" else "score"].get(m)
                    ok = base not in (None, "FAIL") and after not in (None, "FAIL")
                    d.append(after[METRIC] - base[METRIC] if ok else None)
                p = summarize(d)
                fails = sum(r["masked"][mask]["score"].get(m) == "FAIL" for r in R)
                h1a[f"{ds}|{cond}|{mask}|{m}"] = p | {"fails": fails} if p else None
                lines.append([ds, cond, mask, NAMES[m], fmt(p), fails])
    table(md, "Masked minus unmasked error", ["Dataset", "Cond", "Mask", "Method", "Mean diff [95% CI]", "Fails after mask"], lines)
    lines = []
    for (ds, cond), R in by([r for r in study if "masked" in r], lambda r: (r["dataset"], r["cond"])).items():
        for f in sorted({k[-2:] for k in R[0]["masked"]}):
            for m in MATRIX:
                d = []
                for r in R:
                    s = lambda k: r["masked"][k]["self" if ds == "onekp" else "score"].get(m)
                    a, b = s(f"between{f}"), s(f"uniform{f}")
                    d.append(a[METRIC] - b[METRIC] if a not in (None, "FAIL") and b not in (None, "FAIL") else None)
                lines.append([ds, cond, f"{f}%", NAMES[m], fmt(summarize(d))])
    table(md, "Between-group minus uniform mask, same number of masked entries", ["Dataset", "Cond", "Level", "Method", "Mean diff [95% CI]"], lines)
    out["H1a"] = h1a

    # H1b: difference in differences against the unpruned data, on matched replicates (simulated data)
    md.append("\n## H1b: averaging bias\n")
    h1b, lines = {}, []
    sim = [r for r in rows if r["dataset"] in ("njm", "nute") or r["dataset"].startswith("astral2")]
    key = lambda r: (r["dataset"], r["ils"], r["rep"], r["gt"])
    reps = by(sim, key)
    for other in ("asteroid", "astral"):
        gap = lambda r: (lambda x, y: None if x is None or y is None else x - y)(err(r["score"], "astrid2p"), err(r["score"], other))
        for ds in sorted({k[0] for k in reps}):
            for cond in ("c2", "c4", "c8", "u2"):
                d, d_u = [], []
                for k, R in reps.items():
                    if k[0] != ds:
                        continue
                    c = {r["cond"]: r for r in R}
                    if cond in c and "full" in c:
                        g1, g0 = gap(c[cond]), gap(c["full"])
                        d.append(None if g1 is None or g0 is None else g1 - g0)
                    if cond == "c2" and "c2" in c and "u2" in c:
                        g1, g0 = gap(c["c2"]), gap(c["u2"])
                        d_u.append(None if g1 is None or g0 is None else g1 - g0)
                p = summarize(d)
                h1b[f"{ds}|{other}|{cond}-full"] = p
                lines.append([ds, f"ASTRID − {NAMES[other]}", f"{cond} − full", fmt(p)])
                if cond == "c2":
                    p = summarize(d_u)
                    h1b[f"{ds}|{other}|c2-u2"] = p
                    lines.append([ds, f"ASTRID − {NAMES[other]}", "c2 − u2", fmt(p)])
    table(md, "Change in the ASTRID gap (ASTRID = fixed ASTRID-2, equal to ASTRID on complete matrices)",
          ["Dataset", "Gap", "Contrast", "Mean diff [95% CI]"], lines)
    lines = []
    for (ds, cond), R in by([r for r in study if "score_counterfactual" in r], lambda r: (r["dataset"], r["cond"])).items():
        for m in ("njs", "bionjs", "mvrs", "calfill"):
            cf = "self_counterfactual" if ds == "onekp" else "score_counterfactual"
            d = [(lambda x, y: None if x is None or y is None else x - y)(err(score_of(r), m), err(r.get(cf, {}), m)) for r in R]
            p = summarize(d)
            h1b[f"{ds}|{cond}|pruned-counterfactual|{m}"] = p
            lines.append([ds, cond, NAMES[m], fmt(p)])
    table(md, "Pruned minus counterfactual matrix (same missing entries and contributing genes)",
          ["Dataset", "Cond", "Method", "Mean diff [95% CI]"], lines)
    out["H1b"] = h1b

    # H2 and H3: paired comparisons on study-combination data, overall, by dataset, and by dataset and c
    for name, comps in (("H2: calibrated fill-in", H2), ("H3: two-stage method", H3)):
        md.append(f"\n## {name}\n")
        res, lines = {}, []
        groups = {"all": study} | {ds: R for ds, R in by(study, lambda r: r["dataset"]).items()} | \
                 {f"{ds} {c}": R for (ds, c), R in by(study, lambda r: (r["dataset"], r["cond"])).items()}
        for a, b in comps:
            for g, R in groups.items():
                p = summarize(pair_diffs(R, a, b))
                res[f"{a}-{b}|{g}"] = p
                lines.append([f"{NAMES[a]} − {NAMES[b]}", g, fmt(p)])
        table(md, "Paired differences on study-combination data", ["Comparison", "Subset", "Mean diff [95% CI]"], lines)
        out[name.split(":")[0]] = res
    lines = []
    for g, R in by(study, lambda r: (r["dataset"], r.get("ils", ""))).items():
        if g[0] == "onekp":
            continue
        for a, b in H2[:1] + H3[:2]:
            lines.append([g[0], g[1], f"{NAMES[a]} − {NAMES[b]}", fmt(summarize(pair_diffs(R, a, b)))])
    table(md, "Main comparisons by ILS level", ["Dataset", "ILS", "Comparison", "Mean diff [95% CI]"], lines)

    # Failures (all runs, including masked)
    lines = []
    for (ds, cond), R in by(rows, lambda r: (r["dataset"], r["cond"])).items():
        f = collections.Counter(m for r in R for m, v in r["score"].items() if v == "FAIL")
        lines.append([ds, cond, len(R), ", ".join(f"{NAMES.get(m, m)} {k}" for m, k in sorted(f.items())) or "none"])
    table(md, "Failures (no tree returned)", ["Dataset", "Cond", "Runs", "Failures"], lines)

    # Edge types (simulated data): pooled recovery rates
    lines = []
    for (ds, cond), R in by([r for r in sim], lambda r: (r["dataset"], r["cond"])).items():
        for m in METHODS:
            w = np.array([r["score"][m]["within"] for r in R if isinstance(r["score"].get(m), dict) and "within" in r["score"][m]])
            b = np.array([r["score"][m]["between"] for r in R if isinstance(r["score"].get(m), dict) and "between" in r["score"][m]])
            if len(w):
                lines.append([ds, cond, NAMES[m], f"{w[:, 0].sum() / max(w[:, 1].sum(), 1):.3f}", f"{b[:, 0].sum() / max(b[:, 1].sum(), 1):.3f}"])
    table(md, "Recovered fraction of true within-group and between-group edges (u2 and full use the c = 2 groups)",
          ["Dataset", "Cond", "Method", "Within", "Between"], lines)

    # Running times
    lines = []
    for ds, R in by(rows, lambda r: r["dataset"]).items():
        secs = collections.defaultdict(list)
        for r in R:
            for m, s in (r.get("secs") or {}).items():
                if s is not None:
                    secs[m].append(s)
        lines.append([ds] + [f"{np.median(secs[m]):.1f}" if secs.get(m) else "-" for m in METHODS])
    table(md, "Median running time (s)", ["Dataset"] + [NAMES[m] for m in METHODS], lines)

    # Upham case study
    ups = sorted(glob.glob(f"{RES}/upham_*.json"))
    if ups:
        lines = []
        for p in ups:
            u = json.load(open(p))
            for m, v in u["monophyly"].items():
                lines.append([u["order"], u["taxa"], f"{u['missing_frac']:.2f}", NAMES.get(m, m),
                              "FAIL" if v == "FAIL" else f"{v['monophyletic']}/{v['families']}"])
        table(md, "Upham et al. (2019) nuclear loci: families recovered as monophyletic", ["Order", "Taxa", "Missing", "Method", "Monophyletic"], lines)

    open(f"{RES}/summary_{METRIC}.md", "w").write("\n".join(md) + "\n")
    json.dump(out, open(f"{RES}/summary_{METRIC}.json", "w"), indent=1)
    print("\n".join(md))

if __name__ == "__main__":
    main()
