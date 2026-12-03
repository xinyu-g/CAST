"""Table 2 and Figure 1 of the revised proposal (2026-11-08).

Table 2: mean nRF with estimated / true gene trees by condition (unpruned, uniform, c = 2, 4, 8, random studies r2,
fragmentary taxa f50); failures in parentheses. Figure 1: mean nRF against c for seven methods, estimated and true
gene trees side by side. Sources: njm_v2.json, njm_v2_twostart.json, njm_random_studies.json,
njm_random_spfill.json, njm_fragmentary.json (all with the fixed matrix).

  python proposal_figs.py <proposal dir>   ->  <proposal dir>/prelim_table.tex, <proposal dir>/fig_nrf_c.pdf
"""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RES = f"{HERE}/results/full"
OUT = sys.argv[1]
load = lambda n: json.load(open(f"{RES}/{n}.json"))
score_of = lambda f: float(open(f).read().split()[0])


def nrf(sc, m):
    v = sc.get(m)
    return None if v in (None, "FAIL") else v["nRF"]


# one dict per dataset: {"gt", "cond", "s": {method: nRF or None}}
rows = []
ts = {r["run"]: r for r in load("njm_v2_twostart")}
for r in load("njm_v2"):
    ils, rep, gt, cond = r["run"].split("_")
    s = {m: nrf(r["score"], m) for m in ("astral", "astral4", "asteroid", "asteroid_r0", "astrid2p", "njs", "calfill")}
    s["cast_cal"] = nrf(r["score"], "cast")
    t = ts[r["run"]]["score"]
    s |= {"spfill": nrf(t, "spfill"), "cast_sp": nrf(t, "cast_sp"), "cast": nrf(t, "cast2")}
    rows.append({"gt": gt, "cond": cond, "s": s})
sp = {r["run"]: r["score"] for r in load("njm_random_spfill")}
for r in load("njm_random_studies"):
    run = f"{r['ils']}_{r['rep']}_{r['gt']}_{r['cond']}"
    d = f"{HERE}/data/full/njm_rand/{run}"
    s = {m: nrf(r["score"], m) for m in ("astral", "asteroid", "njs", "calfill")}
    s |= {"cast_cal": nrf(r["score"], "cast"), "spfill": nrf(sp[run], "spfill"), "cast_sp": nrf(sp[run], "cast_sp")}
    pick = "cast_cal" if score_of(f"{d}/m.cast.scores.txt") >= score_of(f"{d}/m.cast_sp.scores.txt") else "cast_sp"
    s["cast"] = s[pick]
    rows.append({"gt": r["gt"], "cond": r["cond"], "s": s})
for r in load("njm_fragmentary"):
    s = {m: nrf(r["score"], m) for m in ("astral", "asteroid", "njs", "calfill", "spfill", "cast_cal", "cast_sp", "cast")}
    rows.append({"gt": r["gt"], "cond": r["cond"], "s": s})

TABLE = [("astral", "ASTRAL-III"), ("astral4", "ASTRAL-IV"), ("asteroid", "Asteroid, random starts"),
         ("asteroid_r0", "Asteroid, own start"), ("astrid2p", "ASTRID-2 (fixed)"), ("njs", "NJ*"),
         ("spfill", "Shortest-path fill"), ("calfill", "Calibrated fill"),
         ("cast_sp", "CAST, shortest-path start only"), ("cast_cal", "CAST, calibrated start only"), ("cast", "CAST")]
CONDS = [("full", "unpruned"), ("u2", "uniform"), ("c2", "$c{=}2$"), ("c4", "$c{=}4$"), ("c8", "$c{=}8$"),
         ("r2", "studies, $c{=}2$"), ("f50", "taxa, $f{=}0.5$")]


def cell(gt, cond, m):
    R = [r for r in rows if r["gt"] == gt and r["cond"] == cond]
    if not R or all(m not in r["s"] for r in R):
        return "--", None
    v = [r["s"].get(m) for r in R]
    ok = [x for x in v if x is not None]
    nf = len(v) - len(ok)
    return (f"{np.mean(ok):.3f}" if ok else "--") + (f" ({nf})" if nf else ""), (np.mean(ok) if ok else None)


def fails(gt, cond, m):
    return sum(1 for r in rows if r["gt"] == gt and r["cond"] == cond and m in r["s"] and r["s"][m] is None)


best = {(gt, c): min(v for m, _ in TABLE if (v := cell(gt, c, m)[1]) is not None) for gt in ("est", "true") for c, _ in CONDS}
fail_notes = []
for m, name in TABLE:
    for c, label in CONDS:
        fe, ft = fails("est", c, m), fails("true", c, m)
        if fe or ft:
            fail_notes.append(f"{name} returned no tree on {fe} estimated and {ft} true datasets at {label}")
lines = ["\\begin{table}[t]", "\\centering\\footnotesize", "\\setlength{\\tabcolsep}{3.5pt}",
         "\\caption{\\reviv{Mean nRF with estimated/true gene trees (20 datasets each; lower is better). "
         "Study combination: unpruned to $c{=}8$. Other missingness patterns: random studies with $c{=}2$ and "
         "fragmentary taxa with $f{=}0.5$. -- marks methods not run on a pattern. Bold marks the most accurate "
         "method in each column and gene-tree type (ties at three decimals are all bold). Means use only runs that "
         "returned a tree: " + "; ".join(fail_notes) + ".}}",
         "\\label{tab:prelim}",
         "\\begin{tabular}{@{}l" + "c" * len(CONDS) + "@{}}", "\\toprule",
         " & \\multicolumn{5}{c}{study combination} & random & fragmentary \\\\",
         "\\cmidrule(lr){2-6}",
         "Method & " + " & ".join(c[1] for c in CONDS) + " \\\\", "\\midrule"]
for m, name in TABLE:
    cs = []
    for c, _ in CONDS:
        parts = []
        for gt in ("est", "true"):
            v = cell(gt, c, m)[1]
            if v is None:
                parts.append("--")
            else:
                t = f"{v:.3f}"[1:]  # drop the leading zero to fit the page
                parts.append(f"\\textbf{{{t}}}" if t == f"{best[(gt, c)]:.3f}"[1:] else t)
        cs.append("/".join(parts) if parts != ["--", "--"] else "--")
    if m == "spfill":
        lines.append("\\addlinespace")
    lines.append(f"{name} & " + " & ".join(cs) + " \\\\")
lines += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
open(f"{OUT}/prelim_table.tex", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))

# Figure 1: six categorical colors in fixed order
SERIES = [("astral", "ASTRAL-III", "#2a78d6", "o"), ("cast", "CAST", "#eb6834", "s"),
          ("asteroid", "Asteroid, random", "#1baf7a", "^"), ("asteroid_r0", "Asteroid, own start", "#eda100", "v"),
          ("astrid2p", "ASTRID-2 (fixed)", "#e87ba4", "D"), ("calfill", "Calibrated fill", "#008300", "P"),
          ("spfill", "Shortest-path fill", "#6250d6", "X")]
plt.rcParams.update({"font.size": 8, "font.family": "sans-serif", "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#8a8a85", "xtick.color": "#55554f", "ytick.color": "#55554f"})
fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.6), sharey=True)
xs = [2, 4, 8]
for ax, gt, title in zip(axes, ("est", "true"), ("Estimated gene trees", "True gene trees")):
    for m, name, col, mk in SERIES:
        y = [cell(gt, f"c{c}", m)[1] for c in xs]
        top = m == "astral"  # ASTRAL-III and CAST nearly coincide: draw ASTRAL-III dashed and on top
        ax.plot(xs, y, color=col, lw=1.6 if top else 2, ls=(0, (3, 2)) if top else "-", marker=mk, ms=5, mec="white",
                mew=1, label=name, zorder=4 if top else 3)
    ax.set_xscale("log", base=2)
    ax.set_xticks(xs, [f"$c={c}$" for c in xs])
    ax.set_xlim(1.8, 8.8)
    ax.set_ylim(0, 1.0)
    ax.grid(axis="y", color="#e5e4e0", lw=0.6)
    ax.set_title(title, fontsize=8, loc="left", color="#1f1f1c")
axes[0].set_ylabel("mean nRF (lower is better)")
fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=4, frameon=False, fontsize=6.5,
           bbox_to_anchor=(0.5, 0.0))
fig.tight_layout(rect=(0, 0.1, 1, 1))
fig.savefig(f"{OUT}/fig_nrf_c.pdf", bbox_inches="tight")
fig.savefig(f"{HERE}/results/full/fig_nrf_c.png", dpi=200, bbox_inches="tight")

# Single-panel version with estimated gene trees only, for the shorter proposal (main.tex)
fig, ax = plt.subplots(figsize=(4.2, 2.8))
RENAME = {"calfill": "ASTRID-Cal", "spfill": "ASTRID-SP"}  # method names used in main.tex
# main.tex uses one-round ASTRID-Cal (cal1_all.py): its ASTRID-Cal and CAST values come from cal1.json
CAL1 = [r for r in load("cal1_all") if r["set"] == "njm" and "_est_" in r["run"]]
cal1 = lambda c, k: np.mean([r["score"][k]["nRF"] for r in CAL1 if r["run"].endswith(f"_c{c}")])
for m, name, col, mk in SERIES:
    name = RENAME.get(m, name)
    y = [cal1(c, {"calfill": "astrid_cal", "cast": "cast"}[m]) if m in ("calfill", "cast") else cell("est", f"c{c}", m)[1]
         for c in xs]
    top = m == "astral"
    ax.plot(xs, y, color=col, lw=1.6 if top else 2, ls=(0, (3, 2)) if top else "-", marker=mk, ms=5, mec="white",
            mew=1, label=name, zorder=4 if top else 3)
ax.set_xscale("log", base=2)
ax.set_xticks(xs, [f"$c={c}$" for c in xs])
ax.set_xlim(1.8, 8.8)
ax.set_ylim(0, 1.0)
ax.grid(axis="y", color="#e5e4e0", lw=0.6)
ax.set_ylabel("mean nRF (lower is better)")
ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=False, fontsize=6.5)
fig.tight_layout()
fig.savefig(f"{OUT}/fig_nrf_c_est.pdf", bbox_inches="tight")
fig.savefig(f"{HERE}/results/full/fig_nrf_c_est.png", dpi=200, bbox_inches="tight")

# Table for main.tex: method names of the revised proposal and one-round ASTRID-Cal (cal1_all.py) for ASTRID-Cal,
# CAST-Cal and CAST. Other methods as in the full-results table.
CAL1S = {(r["set"], r["run"]): r for r in load("cal1_all")}
rows2 = []
for r in load("njm_v2"):
    gt, cond = r["run"].split("_")[2:4]
    s = {m: nrf(r["score"], m) for m in ("astral", "astral4", "asteroid", "asteroid_r0", "astrid2p", "njs", "ae", "mf")}
    c, t = CAL1S[("njm", r["run"])]["score"], ts[r["run"]]["score"]
    s |= {"spfill": nrf(t, "spfill"), "cast_sp": nrf(t, "cast_sp"), "calfill": nrf(c, "astrid_cal"),
          "cast_cal": nrf(c, "cast_cal"), "cast": nrf(c, "cast")}
    rows2.append({"gt": gt, "cond": cond, "s": s})
for r in load("njm_random_studies"):
    run = f"{r['ils']}_{r['rep']}_{r['gt']}_{r['cond']}"
    c = CAL1S[("rand", run)]["score"]
    s = {m: nrf(r["score"], m) for m in ("astral", "asteroid", "njs")}
    s |= {"spfill": nrf(sp[run], "spfill"), "cast_sp": nrf(sp[run], "cast_sp"), "calfill": nrf(c, "astrid_cal"),
          "cast_cal": nrf(c, "cast_cal"), "cast": nrf(c, "cast")}
    rows2.append({"gt": r["gt"], "cond": r["cond"], "s": s})
for r in load("njm_fragmentary"):
    run = f"{r['ils']}_{r['rep']}_{r['gt']}_{r['cond']}"
    c = CAL1S[("frag", run)]["score"]
    s = {m: nrf(r["score"], m) for m in ("astral", "asteroid", "njs", "spfill", "cast_sp")}
    s |= {"calfill": nrf(c, "astrid_cal"), "cast_cal": nrf(c, "cast_cal"), "cast": nrf(c, "cast")}
    rows2.append({"gt": r["gt"], "cond": r["cond"], "s": s})
rows = rows2  # cell() and fails() read the global rows
TABLE2 = [("astral", "ASTRAL-III"), ("astral4", "ASTRAL-IV"), ("asteroid", "Asteroid, random starts"),
          ("asteroid_r0", "Asteroid, own start"), ("astrid2p", "ASTRID-2, modified"), ("njs", "NJ*"),
          ("ae", "AE"), ("mf", "MF"), ("spfill", "ASTRID-SP"), ("calfill", "ASTRID-Cal"), ("cast_sp", "CAST-SP"), ("cast_cal", "CAST-Cal"),
          ("cast", "CAST")]
best = {(gt, c): min(v for m, _ in TABLE2 if (v := cell(gt, c, m)[1]) is not None) for gt in ("est", "true") for c, _ in CONDS}
def fail_note(m, name):
    parts = []
    for c, label in CONDS:
        fe, ft = fails("est", c, m), fails("true", c, m)
        if fe or ft:
            word = lambda k: "one" if k == 1 else str(k)
            what = " and ".join(f"{word(n)} {k}" for n, k in ((fe, "estimated"), (ft, "true")) if n)
            parts.append(f"{name} returned no tree on {what} dataset{'s' if fe + ft > 1 else ''} at {label}")
    return parts
fn = [x for m, name in TABLE2 for x in fail_note(m, name)]
CONDS2 = [("full", "unpruned"), ("u2", "uniform"), ("c2", "$c{=}2$"), ("c4", "$c{=}4$"), ("c8", "$c{=}8$"),
          ("r2", "$c{=}2$"), ("f50", "$f{=}0.5$")]
L = ["\\begin{table}[t]", "\\centering\\footnotesize", "\\setlength{\\tabcolsep}{2.5pt}",
     "\\caption{\\reviv{Mean nRF in the preliminary runs with 200 genes, shown as estimated/true gene trees. Each value "
     "averages 20 datasets, and lower is better. Bold marks the most accurate method in each column and gene-tree type. "
     "A dash marks a method not yet run on a pattern.}}", "\\label{tab:prelim}", "\\vspace{2pt}",
     "\\begin{tabular*}{\\linewidth}{@{\\extracolsep{\\fill}}l" + "c" * len(CONDS2) + "@{}}", "\\toprule",
     " & \\multicolumn{5}{c}{study combination} & random studies & fragmentary taxa \\\\",
     "\\cmidrule(lr){2-6}\\cmidrule(lr){7-7}\\cmidrule(l){8-8}",
     "Method & " + " & ".join(c[1] for c in CONDS2) + " \\\\", "\\midrule"]
for m, name in TABLE2:
    cs = []
    for c, _ in CONDS2:
        parts = []
        for gt in ("est", "true"):
            v = cell(gt, c, m)[1]
            t = None if v is None else f"{v:.3f}"[1:]
            parts.append("--" if t is None else (f"\\textbf{{{t}}}" if t == f"{best[(gt, c)]:.3f}"[1:] else t))
        cs.append("/".join(parts) if parts != ["--", "--"] else "--")
    if m == "spfill":
        L.append("\\addlinespace")
    L.append(f"{name} & " + " & ".join(cs) + " \\\\")
L += ["\\bottomrule", "\\end{tabular*}", "\\par\\smallskip\\raggedright Means use only runs that returned a tree. " +
      (", and ".join(fn) if len(fn) < 3 else "; ".join(fn)) + ".", "\\end{table}"]

open(f"{OUT}/prelim_table_main.tex", "w").write("\n".join(L) + "\n")

# Two-panel Figure 1 for main.tex (estimated and true gene trees), new names, one-round ASTRID-Cal (rows = rows2)
fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.6), sharey=True)
for ax, gt, title in zip(axes, ("est", "true"), ("Estimated gene trees", "True gene trees")):
    for m, name, col, mk in SERIES:
        name = {"calfill": "ASTRID-Cal", "spfill": "ASTRID-SP", "astrid2p": "ASTRID-2, modified"}.get(m, name)
        y = [cell(gt, f"c{c}", m)[1] for c in xs]
        top = m == "astral"
        ax.plot(xs, y, color=col, lw=1.6 if top else 2, ls=(0, (3, 2)) if top else "-", marker=mk, ms=5, mec="white",
                mew=1, label=name, zorder=4 if top else 3)
    ax.set_xscale("log", base=2)
    ax.set_xticks(xs, [f"$c={c}$" for c in xs])
    ax.set_xlim(1.8, 8.8)
    ax.set_ylim(0, 1.0)
    ax.grid(axis="y", color="#e5e4e0", lw=0.6)
    ax.set_title(title, fontsize=8, loc="left", color="#1f1f1c")
axes[0].set_ylabel("mean nRF (lower is better)")
fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=4, frameon=False, fontsize=6.5,
           bbox_to_anchor=(0.5, 0.0))
fig.tight_layout(rect=(0, 0.1, 1, 1))
fig.savefig(f"{OUT}/fig_nrf_c_main.pdf", bbox_inches="tight")
fig.savefig(f"{HERE}/results/full/fig_nrf_c_main.png", dpi=200, bbox_inches="tight")
