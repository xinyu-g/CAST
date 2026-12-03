"""Summary of v2_rerun.py (Nute with the fixed matrix), plus an old-versus-new comparison.

Mirrors analyze_njm_v2.py for datasets whose conditions are full/u2/c2 only, and adds a section comparing the new
scores with the ones computed from the buggy matrix (row.json in each run dir, written before 2026-11-08). The
old-versus-new section is the point of the rerun: it says whether the root bug changed any conclusion.

Paired differences are first minus second over datasets where both returned a tree, with 95% bootstrap intervals
(analyze_full.summarize; 2,000 resamples).

  python analyze_v2.py [nute]  ->  results/full/<ds>_v2_summary.{md,json}
"""
import json, os, sys
import numpy as np
from analyze_full import summarize, fmt
from analyze_njm_v2 import METHODS, NAMES, err, pair

HERE = os.path.dirname(os.path.abspath(__file__))
RES = f"{HERE}/results/full"
CONDS = ["full", "u2", "c2"]
OLD_METHODS = ["astral", "asteroid", "twostage", "calfill", "astrid2p", "astrid2", "njs", "bionjs", "mvrs"]
OLD_NEW = {"twostage": "cast"}  # renamed between the pilot and the rerun


def load(ds):
    rows = json.load(open(f"{RES}/{ds}_v2.json"))
    for r in rows:
        ils, rep, gt, cond = r["run"].split("_")
        r |= {"ils": ils, "rep": int(rep), "gt": gt, "cond": cond,
              "old": json.load(open(f"{HERE}/data/full/{ds}/{r['run']}/row.json"))}
    return rows


def old_err(r, m, metric="nRF"):
    v = r["old"].get("score", {}).get(m)
    return None if v in (None, "FAIL") else v[metric]


def main():
    ds = sys.argv[1] if len(sys.argv) > 1 else "nute"
    rows = load(ds)
    out, md = {}, [f"# {ds} with the fixed matrix (v2_rerun.py)", "",
                   f"{len(rows)} datasets: 2 heights × replicates × true/estimated gene trees × {len(CONDS)} conditions. "
                   "First − second, 95% bootstrap CI; negative = first is more accurate.", ""]

    for gt in ("est", "true"):
        md += [f"## Mean nRF, {gt} gene trees (F = failures)", "",
               "| cond | missing | " + " | ".join(NAMES[m] for m in METHODS) + " |", "|" + "---|" * (len(METHODS) + 2)]
        for cond in CONDS:
            R = [r for r in rows if r["gt"] == gt and r["cond"] == cond]
            cells = []
            for m in METHODS:
                v = [err(r, m) for r in R]
                ok = [x for x in v if x is not None]
                cells.append(("-" if not ok else f"{np.mean(ok):.3f}") + (f" ({len(v) - len(ok)}F)" if len(v) > len(ok) else ""))
            md.append(f"| {cond} | {np.mean([r['matrix']['missing_frac'] for r in R]):.2f} | " + " | ".join(cells) + " |")
        md.append("")

    inc = [r for r in rows if r["cond"] == "c2"]
    sections = {
        "H2 (calibrated fill-in vs baselines)": [("calfill", b) for b in ("astrid2p", "njs", "bionjs", "mvrs", "ae", "mf", "tri")],
        "H3 (CAST vs its parts and references)": [("cast", b) for b in ("calfill", "asteroid", "asteroid_r0", "njs", "astral", "astral4")],
        "ASTRAL-IV vs ASTRAL-III": [("astral4", "astral")],
    }
    for title, pairs in sections.items():
        md += [f"## {title}, c2", "", "| pair | est | true | both |", "|---|---|---|---|"]
        for a, b in pairs:
            cells = [pair([r for r in inc if gt in (None, r["gt"])], a, b) for gt in ("est", "true", None)]
            out[f"{a}-{b}"] = cells
            md.append(f"| {NAMES[a]} − {NAMES[b]} | " + " | ".join(fmt(c) for c in cells) + " |")
        md.append("")

    # H1b: gap to ASTRAL, c2 vs full and vs u2
    key = lambda r: (r["ils"], r["rep"], r["gt"])
    by = {(key(r), r["cond"]): r for r in rows}
    md += ["## H1b (gap to ASTRAL-III: e_X − e_ASTRAL; difference of gaps, c2 minus control)", "",
           "| X | gap full | gap u2 | gap c2 | c2 − full | c2 − u2 |", "|---|---|---|---|---|---|"]
    for m in ("astrid2p", "calfill", "asteroid", "cast"):
        gaps, diffs = {}, {}
        for cond in CONDS:
            gaps[cond] = np.mean([err(r, m) - err(r, "astral") for r in rows if r["cond"] == cond and err(r, m) is not None])
        for ctrl in ("full", "u2"):
            d = []
            for k in {key(r) for r in rows}:
                a, b = by.get((k, "c2")), by.get((k, ctrl))
                ok = a and b and None not in (err(a, m), err(b, m))
                d.append((err(a, m) - err(a, "astral")) - (err(b, m) - err(b, "astral")) if ok else None)
            diffs[ctrl] = summarize(d)
        out[f"H1b-{m}"] = diffs
        md.append(f"| {NAMES[m]} | {gaps['full']:+.3f} | {gaps['u2']:+.3f} | {gaps['c2']:+.3f} | "
                  f"{fmt(diffs['full'])} | {fmt(diffs['u2'])} |")
    md.append("")

    # The point of the rerun: did the root bug change anything?
    md += ["## Fixed matrix minus buggy matrix (same datasets, nRF)", "",
           "Negative = the fixed matrix is more accurate. Methods that read the gene trees directly "
           "(ASTRAL-III, Asteroid) are unaffected and serve as a control.", "",
           "| method | full | u2 | c2 | all |", "|---|---|---|---|---|"]
    for om in OLD_METHODS:
        nm = OLD_NEW.get(om, om)
        cells, keep = [], []
        for cond in CONDS + [None]:
            R = [r for r in rows if cond in (None, r["cond"])]
            d = [None if err(r, nm) is None or old_err(r, om) is None else err(r, nm) - old_err(r, om) for r in R]
            s = summarize(d)
            cells.append(s)
            if cond is None:
                keep = s
        out[f"fix-{nm}"] = keep
        md.append(f"| {NAMES.get(nm, nm)} | " + " | ".join(fmt(c) for c in cells) + " |")
    md.append("")

    old_mf = np.mean([r["old"]["missing_frac"] for r in rows if r["cond"] == "c2"])
    new_mf = np.mean([r["matrix"]["missing_frac"] for r in rows if r["cond"] == "c2"])
    md += [f"Mean missing fraction at c2: {old_mf:.4f} before the fix, {new_mf:.4f} after.", ""]

    fails = {}
    for r in rows:
        for m, why in r.get("fail", {}).items():
            fails[f"{m}: {why}"] = fails.get(f"{m}: {why}", 0) + 1
    md += ["## Failures", ""] + ([f"- {k}: {v}" for k, v in sorted(fails.items())] or ["- none"]) + [""]

    json.dump(out, open(f"{RES}/{ds}_v2_summary.json", "w"), indent=1)
    open(f"{RES}/{ds}_v2_summary.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
