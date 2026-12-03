"""Summary of njm_v2.py (NJMerge rerun with the fixed matrix) for the revised proposal.

Paired differences are first minus second over datasets where both returned a tree, with 95% bootstrap intervals
(analyze_full.summarize; 2,000 resamples). Datasets are paired within (height, replicate, gene-tree type).

  python analyze_njm_v2.py  ->  results/full/njm_v2_summary.{md,json}
"""
import json, os
import numpy as np
from analyze_full import summarize, fmt
HERE = os.path.dirname(os.path.abspath(__file__))
RES = f"{HERE}/results/full"
METHODS = ["astral", "astral4", "asteroid", "asteroid_r0", "cast", "calfill", "tri", "ae", "mf", "astrid2p", "astrid2", "njs", "bionjs", "mvrs"]
NAMES = {"astral": "ASTRAL-III", "astral4": "ASTRAL-IV", "asteroid": "Asteroid", "asteroid_r0": "Asteroid -r 0", "cast": "CAST", "calfill": "Calibrated fill-in",
         "tri": "Triangle fill", "ae": "B&B AE", "mf": "B&B MF", "astrid2p": "ASTRID-2 fixed",
         "astrid2": "ASTRID-2 released", "njs": "NJ*", "bionjs": "BioNJ*", "mvrs": "MVR*"}
CONDS = ["full", "u2", "c2", "c4", "c8"]


def load():
    rows = json.load(open(f"{RES}/njm_v2.json"))
    for r in rows:
        ils, rep, gt, cond = r["run"].split("_")
        r |= {"ils": ils, "rep": int(rep), "gt": gt, "cond": cond}
    return rows


def err(r, m, metric="nRF"):
    v = r["score"].get(m)
    return None if v in (None, "FAIL") else v[metric]


def pair(rows, a, b, metric="nRF"):
    return summarize([None if err(r, a, metric) is None or err(r, b, metric) is None else err(r, a, metric) - err(r, b, metric)
                      for r in rows])


def main():
    rows = load()
    out, md = {}, ["# NJMerge with the fixed matrix (njm_v2.py)", "",
                   "200 datasets: heights 10M/500K × replicates 1–10 × true/estimated gene trees × 5 conditions. "
                   "First − second, 95% bootstrap CI; negative = first is more accurate.", ""]
    unresolved = sum(1 for r in rows for m in METHODS if err(r, m) is not None and r["score"][m]["resolved"] < 1)
    md += [f"Trees with unresolved nodes: {unresolved} (so nFN = nFP = nRF everywhere else).", ""]
    for gt in ("est", "true"):
        md += [f"## Mean nRF, {gt} gene trees (F = failures)", "",
               "| cond | missing | disconnected | " + " | ".join(NAMES[m] for m in METHODS) + " |", "|" + "---|" * (len(METHODS) + 3)]
        for cond in CONDS:
            R = [r for r in rows if r["gt"] == gt and r["cond"] == cond]
            cells = []
            for m in METHODS:
                v = [err(r, m) for r in R]
                ok = [x for x in v if x is not None]
                cells.append(("-" if not ok else f"{np.mean(ok):.3f}") + (f" ({len(v) - len(ok)}F)" if len(v) > len(ok) else ""))
            md.append(f"| {cond} | {np.mean([r['matrix']['missing_frac'] for r in R]):.2f} | "
                      f"{sum(not r['matrix']['connected'] for r in R)} | " + " | ".join(cells) + " |")
        md.append("")
    inc = [r for r in rows if r["cond"] in ("c2", "c4", "c8")]
    sections = {
        "H2 (calibrated fill-in vs baselines)": [("calfill", b) for b in ("astrid2p", "njs", "bionjs", "mvrs", "ae", "mf", "tri")],
        "H3 (CAST vs its parts and references)": [("cast", b) for b in ("calfill", "asteroid", "asteroid_r0", "njs", "astral", "astral4")],
        "ASTRAL-IV vs ASTRAL-III": [("astral4", "astral")],
        "Asteroid starts": [("asteroid_r0", "asteroid")],
    }
    for title, pairs in sections.items():
        md += [f"## {title}, c2–c8", "", "| pair | est | true | both |", "|---|---|---|---|"]
        for a, b in pairs:
            cells = [pair([r for r in inc if gt in (None, r["gt"])], a, b) for gt in ("est", "true", None)]
            out[f"{a}-{b}"] = cells
            md.append(f"| {NAMES[a]} − {NAMES[b]} | " + " | ".join(fmt(c) for c in cells) + " |")
        md.append("")
    # H1a: loss grows with c
    md += ["## H1a (error at larger c minus smaller c, same replicate and gene-tree type)", "", "| method | c4 − c2 | c8 − c4 |", "|---|---|---|"]
    key = lambda r: (r["ils"], r["rep"], r["gt"])
    by = {(key(r), r["cond"]): r for r in rows}
    for m in ("astral", "asteroid", "cast", "calfill", "astrid2p", "njs"):
        cells = []
        for lo, hi in (("c2", "c4"), ("c4", "c8")):
            d = []
            for k in {key(r) for r in rows}:
                a, b = by.get((k, hi)), by.get((k, lo))
                d.append(None if a is None or b is None or err(a, m) is None or err(b, m) is None else err(a, m) - err(b, m))
            cells.append(summarize(d))
        out[f"H1a-{m}"] = cells
        md.append(f"| {NAMES[m]} | {fmt(cells[0])} | {fmt(cells[1])} |")
    md.append("")
    # H1b: gap to ASTRAL, c2 vs full and vs u2
    md += ["## H1b (gap to ASTRAL-III: e_X − e_ASTRAL; difference of gaps, c2 minus control)", "",
           "| X | gap full | gap u2 | gap c2 | c2 − full | c2 − u2 |", "|---|---|---|---|---|---|"]
    for m in ("astrid2p", "calfill", "asteroid", "cast"):
        gaps, diffs = {}, {}
        for cond in ("full", "u2", "c2"):
            gaps[cond] = np.mean([err(r, m) - err(r, "astral") for r in rows if r["cond"] == cond and err(r, m) is not None])
        for ctrl in ("full", "u2"):
            d = []
            for k in {key(r) for r in rows}:
                a, b = by.get((k, "c2")), by.get((k, ctrl))
                ok = a and b and None not in (err(a, m), err(b, m))
                d.append((err(a, m) - err(a, "astral")) - (err(b, m) - err(b, "astral")) if ok else None)
            diffs[ctrl] = summarize(d)
        out[f"H1b-{m}"] = diffs
        md.append(f"| {NAMES[m]} | {gaps['full']:+.3f} | {gaps['u2']:+.3f} | {gaps['c2']:+.3f} | {fmt(diffs['full'])} | {fmt(diffs['u2'])} |")
    md.append("")
    fails = {}
    for r in rows:
        for m, why in r.get("fail", {}).items():
            fails.setdefault(f"{m}: {why}", 0)
            fails[f"{m}: {why}"] += 1
    md += ["## Failures", ""] + [f"- {k}: {v}" for k, v in sorted(fails.items())] + [""]
    json.dump(out, open(f"{RES}/njm_v2_summary.json", "w"), indent=1)
    open(f"{RES}/njm_v2_summary.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
