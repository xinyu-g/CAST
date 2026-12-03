"""Summarize the evaluation grid (replicates 4-13): paired comparisons with bootstrap intervals,
failure rates, method rankings by condition, and the equal-density configuration comparison (H1).

Writes results/eval_summary.md and results/eval_summary.json.
"""
import collections, glob, json, os, random
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
METHODS = ["astral", "astrid2cal", "calfill", "astrid2p", "wastrid", "bionjs", "njs", "mvrs", "q_part", "q_full", "astrid2"]
NAMES = {"astral": "ASTRAL", "astrid2cal": "ASTRID-2 fixed + calibrated", "calfill": "Calibrated fill + FastME",
         "astrid2p": "ASTRID-2 fixed", "wastrid": "wASTRID", "bionjs": "BioNJ*", "njs": "NJ*", "mvrs": "MVR*",
         "q_part": "Quartets + wQMC (partial)", "q_full": "Quartets + wQMC (full)", "astrid2": "ASTRID-2 released"}
COMPARISONS = [("astrid2cal", "astrid2p"), ("calfill", "astrid2p"), ("astrid2p", "astrid2"),
               ("bionjs", "astrid2p"), ("q_part", "bionjs"), ("q_part", "astrid2p"), ("q_part", "q_full"),
               ("astrid2cal", "astral")]

def nrf(row, m):
    v = row["score"].get(m)
    return None if v in (None, "FAIL") else v["nRF"]

def boot_ci(d, reps=2000, seed=0):
    rng = random.Random(seed)
    d = list(d)
    means = sorted(np.mean([rng.choice(d) for _ in d]) for _ in range(reps))
    return means[int(0.025 * reps)], means[int(0.975 * reps)]

def paired(rows, a, b):
    d = [nrf(r, a) - nrf(r, b) for r in rows if nrf(r, a) is not None and nrf(r, b) is not None]
    if len(d) < 3:
        return None
    lo, hi = boot_ci(d)
    return {"n": len(d), "mean": float(np.mean(d)), "ci": [float(lo), float(hi)],
            "better": sum(x < 0 for x in d), "tie": sum(x == 0 for x in d), "worse": sum(x > 0 for x in d)}

def main():
    rows = [json.load(open(p)) for p in glob.glob(f"{HERE}/results/grid/*.json")]
    rows = [r for r in rows if r["rep"] >= 4]
    groups = collections.defaultdict(list)
    for r in rows:
        groups[r["cond"]].append(r)
    out = {"n_datasets": len(rows), "conditions": {}}
    md = [f"# Evaluation grid (replicates 4-13): {len(rows)} datasets\n"]
    md.append("## Mean nRF by condition (failures excluded; failure counts in parentheses)\n")
    md.append("| Condition | n | Density | " + " | ".join(NAMES[m] for m in METHODS) + " |")
    md.append("|" + "---|" * (3 + len(METHODS)))
    for cond in sorted(groups, key=lambda c: (c.startswith("nute"), c)):
        R = groups[cond]
        cells = []
        for m in METHODS:
            v = [nrf(r, m) for r in R if nrf(r, m) is not None]
            fails = len(R) - len(v)
            cells.append(f"{np.mean(v):.3f}" + (f" ({fails})" if fails else "") if v else "-")
        md.append(f"| {cond} | {len(R)} | {np.mean([r['density'] for r in R]):.2f} | " + " | ".join(cells) + " |")
        out["conditions"][cond] = {"n": len(R), "density": float(np.mean([r["density"] for r in R])),
                                   "comparisons": {f"{a}-{b}": paired(R, a, b) for a, b in COMPARISONS}}
    study = [r for r in rows if r["cond"].startswith("c")]
    md.append("\n## Paired differences over all study-combination datasets (negative = first method better)\n")
    md.append("| Comparison | n | Mean diff | 95% CI | Better / tie / worse |")
    md.append("|---|---|---|---|---|")
    out["overall"] = {}
    for a, b in COMPARISONS:
        p = paired(study, a, b)
        out["overall"][f"{a}-{b}"] = p
        if p:
            md.append(f"| {NAMES[a]} vs {NAMES[b]} | {p['n']} | {p['mean']:+.3f} | [{p['ci'][0]:+.3f}, {p['ci'][1]:+.3f}] "
                      f"| {p['better']} / {p['tie']} / {p['worse']} |")
    for split in ("ils", "gt"):
        md.append(f"\n### By {split}\n")
        md.append("| " + split + " | Comparison | n | Mean diff | 95% CI |")
        md.append("|---|---|---|---|---|")
        for val in sorted({r[split] for r in study}):
            S = [r for r in study if r[split] == val]
            for a, b in COMPARISONS[:2]:
                p = paired(S, a, b)
                if p:
                    md.append(f"| {val} | {NAMES[a]} vs {NAMES[b]} | {p['n']} | {p['mean']:+.3f} | [{p['ci'][0]:+.3f}, {p['ci'][1]:+.3f}] |")
    # H1: does the configuration matter beyond density? least-squares fit of nRF on density, density^2,
    # ILS, gene-tree kind, with and without indicators for c.
    md.append("\n## H1: configuration beyond density (least squares, fixed ASTRID-2 and calibrated ASTRID-2)\n")
    md.append("| Method | n | R^2 density-only | R^2 + number of studies | Coefficient c=4 | Coefficient c=8 |")
    md.append("|---|---|---|---|---|---|")
    for m in ("astrid2p", "astrid2cal", "astral"):
        S = [r for r in study if nrf(r, m) is not None]
        y = np.array([nrf(r, m) for r in S])
        dens = np.array([r["density"] for r in S])
        base = np.column_stack([np.ones(len(S)), dens, dens ** 2,
                                [r["ils"] == "high" for r in S], [r["gt"] == "est" for r in S]]).astype(float)
        cs = np.column_stack([[r["cond"].startswith("c4") for r in S], [r["cond"].startswith("c8") for r in S]]).astype(float)
        def r2(X):
            beta, *_ = np.linalg.lstsq(X, y, rcond=None)
            res = y - X @ beta
            return 1 - res @ res / ((y - y.mean()) @ (y - y.mean())), beta
        r2a, _ = r2(base)
        r2b, beta = r2(np.column_stack([base, cs]))
        md.append(f"| {NAMES[m]} | {len(S)} | {r2a:.3f} | {r2b:.3f} | {beta[-2]:+.3f} | {beta[-1]:+.3f} |")
    open(f"{HERE}/results/eval_summary.md", "w").write("\n".join(md) + "\n")
    json.dump(out, open(f"{HERE}/results/eval_summary.json", "w"), indent=1)
    print("\n".join(md))

if __name__ == "__main__":
    main()
