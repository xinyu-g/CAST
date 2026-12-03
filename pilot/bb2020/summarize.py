"""Summarize the B&B Table 3 reproduction: results/full/bb2020_repro.{json,md}.

Reads results/full/bb2020_repro_g<G>.json for every G present. Mean nRF ± standard error over reps (as the paper
reports), next to the paper's TN93 values, plus the same means without reps 03 and 08 (near-zero substitution
rates).
"""
import glob, json, os, re
import numpy as np

R = "/tmp/proj_pilot/results/full"
PAPER = {"ae": {400: 0.36, 1024: 0.39, 2500: 0.40, 5625: 0.41, 10100: 0.43},
         "mf": {400: 0.36, 1024: 0.40, 2500: 0.41, 5625: 0.44, 10100: 0.59}}
LOW_RATE = {"03", "08"}

def stat(v):
    v = np.array(v, dtype=float)
    se = v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else float("nan")
    return round(float(v.mean()), 3), round(float(se), 3), len(v)

def main():
    rows = []
    for f in sorted(glob.glob(f"{R}/bb2020_repro_g*.json")):
        rows += json.load(open(f))
    out, lines = [], ["# B&B 2020 Table 3 reproduction (201 taxa, TN93, FastME, nRF vs true species tree)", "",
                      "g = genes per block (block 1 = genes 1..g lost by n1 taxa, block 2 = genes g+1..2g lost by n2 others).",
                      "Mean ± SE over reps; 'excl. 03, 08' drops the two near-zero-rate reps. Paper = Table 3, TN93.", "",
                      "| g | method | missing | nRF all reps | n | nRF excl. 03, 08 | n | paper | all − paper | mean s |",
                      "|---|---|---|---|---|---|---|---|---|---|"]
    for g in sorted({r["g"] for r in rows}):
        for m in ["complete", "ae", "mf", "tri"]:
            for lv in sorted({r["level"] for r in rows if r["g"] == g and r["method"] == m}):
                sel = [r for r in rows if r["g"] == g and r["method"] == m and r["level"] == lv and r["status"] == "ok"]
                fails = sum(1 for r in rows if r["g"] == g and r["method"] == m and r["level"] == lv and r["status"] != "ok")
                a = stat([r["nRF"] for r in sel])
                b = stat([r["nRF"] for r in sel if r["rep"] not in LOW_RATE])
                p = PAPER.get(m, {}).get(lv)
                secs = round(float(np.mean([r["seconds"] for r in sel])), 0) if m != "complete" else ""
                row = {"g": g, "method": m, "missing": lv, "nRF_mean": a[0], "nRF_se": a[1], "n": a[2],
                       "nRF_mean_excl": b[0], "nRF_se_excl": b[1], "n_excl": b[2], "paper": p, "fails": fails,
                       "reps": sorted(r["rep"] for r in sel), "nQD_mean": stat([r["nQD"] for r in sel])[0]}
                out.append(row)
                diff = f"{a[0] - p:+.3f}" if p is not None else ""
                lines.append(f"| {g} | {m} | {lv} | {a[0]:.3f} ± {a[1]:.3f} | {a[2]} | {b[0]:.3f} ± {b[1]:.3f} | {b[2]} | "
                             f"{'' if p is None else p} | {diff} | {secs} |" + (f" {fails} FAIL" if fails else ""))
    json.dump(out, open(f"{R}/bb2020_repro.json", "w"), indent=1)
    open(f"{R}/bb2020_repro.md", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))

if __name__ == "__main__":
    main()
