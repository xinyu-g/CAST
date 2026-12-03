"""LaTeX tables for the final report (2026-11-25), from results/full/report_stats.json, timing.json and
astral2_cast_v2.json, written to ../../Report/tables/.

  tab_sc200.tex     mean nRF of every method under study combination and its controls, 200 genes
  tab_genes.tex     mean nRF at 500 and 1000 genes (supplement)
  tab_other.tex     mean nRF under random studies, fragmentary taxa and clade-based deletion (both gene-tree types)
  tab_time.tex      mean single-core running time (supplement)
  tab_astral2.tex   ASTRAL-II 201-taxon datasets (if astral2_cast_v2.json exists)

  python report_tables.py
"""
import json, os, statistics as S
HERE = os.path.dirname(os.path.abspath(__file__))
R = f"{HERE}/results/full"
OUT = os.path.realpath(f"{HERE}/../../Report/tables")
os.makedirs(OUT, exist_ok=True)
st = json.load(open(f"{R}/report_stats.json"))
NAMES = [("astral", "ASTRAL-III"), ("astral4", "ASTRAL-IV"), ("asteroid", "Asteroid, random starts"),
         ("asteroid_r0", "Asteroid, own start"), ("astrid2p", "ASTRID-2"),
         ("njs", "NJ*"), ("bionjs", "BioNJ*"), ("mvrs", "MVR*"), ("ae", "AE"), ("mf", "MF"), ("tri", "Triangle fill"),
         ("spfill", "SP-tree"), ("calfill", "Cal-tree"), ("cast_sp", "CAST-SP"), ("cast_cal", "CAST-Cal"),
         ("cast", "CAST")]


def cell(c, best):
    if c is None or c["mean"] is None:
        return "--"
    s = f'{c["mean"]:.3f}'
    if best is not None and abs(c["mean"] - best) < 5e-4:
        s = f"\\textbf{{{s}}}"
    if c.get("fail"):
        s += f'$^{{{c["fail"]}}}$'
    return s


def table(cols, getter, methods, caption, label, header, groups=None, size="\\footnotesize", tight=False):
    best = {}
    for col in cols:
        vals = [getter(m, col)["mean"] for m, _ in methods if getter(m, col) and getter(m, col)["mean"] is not None]
        best[col] = min(vals) if vals else None
    L = ["\\begin{table}[t]", "\\centering" + size + ("\\setlength{\\tabcolsep}{3.5pt}" if tight else ""),
         f"\\caption{{{caption}}}\\label{{{label}}}",
         "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}l" + "r" * len(cols) + "@{}}", "\\toprule"]
    if groups:
        L.append(" & " + " & ".join(f"\\multicolumn{{{n}}}{{c}}{{{g}}}" for g, n in groups) + " \\\\")
        pos, rules = 2, []
        for g, n in groups:
            rules.append(f"\\cmidrule(lr){{{pos}-{pos + n - 1}}}")
            pos += n
        L.append(" ".join(rules))
    L += ["Method & " + " & ".join(header) + " \\\\", "\\midrule"]
    for m, name in methods:
        if m == "cast":
            L.append("\\midrule")
        L.append(f"{name} & " + " & ".join(cell(getter(m, c), best[c]) for c in cols) + " \\\\")
    L += ["\\bottomrule", "\\end{tabular*}", "\\end{table}"]
    return "\n".join(L) + "\n"


CONDS = ["full", "u2", "c2", "c4", "c8"]
HDR = ["unpr.", "unif.", "$c{=}2$", "$c{=}4$", "$c{=}8$"]
sc = st["means_sc"]
cols = [("est", c) for c in CONDS] + [("true", c) for c in CONDS]
g = lambda ng: (lambda m, col: sc[f"{ng}/{col[0]}"][col[1]].get(m))
open(f"{OUT}/tab_sc200.tex", "w").write(table(
    cols, g(200), NAMES,
    "Mean nRF under study combination and its controls with 200 genes per dataset. Each cell averages 20 datasets, "
    "ten replicates at each of the two ILS levels. The best value in each column is in bold. A superscript gives the number of "
    "datasets on which the method returned no tree, and the mean is then over the remaining datasets. On the "
    "unpruned data and the uniform control, the matrix is complete and both fills leave it unchanged. "
    "The SP-tree and the Cal-tree then coincide, as do CAST-SP, CAST-Cal and CAST.",
    "tab:sc200", HDR * 2, [("Estimated gene trees", 5), ("True gene trees", 5)]))
NAMES_G = [x for x in NAMES if x[0] not in ("astrid2", "ae", "mf", "tri")]
for ng in (500, 1000):
    pass
colsg = [(ng, gt, c) for ng in (500, 1000) for gt in ("est", "true") for c in ("c2", "c4", "c8")]
gg = lambda m, col: sc[f"{col[0]}/{col[1]}"][col[2]].get(m)
open(f"{OUT}/tab_genes.tex", "w").write(table(
    colsg, gg, NAMES_G,
    "Mean nRF under study combination with 500 and 1000 genes per dataset. Each cell averages 20 datasets, ten replicates at each "
    "of the two ILS levels. AE, MF and the triangle fill were not run with more than 200 genes.",
    "tab:genes", ["$c{=}2$", "$c{=}4$", "$c{=}8$"] * 4,
    [("500 genes, estimated", 3), ("500 genes, true", 3), ("1000 genes, estimated", 3), ("1000 genes, true", 3)],
    size="\\footnotesize", tight=True))
mo = st["means_other"]
colso = [("unpr", "full")] + [("rand", c) for c in ("r2", "r4", "r8")] + [("frag", c) for c in ("f25", "f50", "f75")] + \
        [("clade", c) for c in ("B", "OB", "O")]
def unpr(m):
    """Unpruned reference for the other patterns: the 200-gene full runs, pooled over both gene-tree types (20 + 20)."""
    a, b = sc["200/est"]["full"].get(m), sc["200/true"]["full"].get(m)
    if not a or not b or a["mean"] is None or b["mean"] is None:
        return None
    return {"mean": (a["mean"] + b["mean"]) / 2, "fail": (a.get("fail") or 0) + (b.get("fail") or 0)}


go = lambda m, col: unpr(m) if col[0] == "unpr" else mo[col[0]][col[1]].get(m)
NAMES_O = [x for x in NAMES if x[0] != "astrid2"]
open(f"{OUT}/tab_other.tex", "w").write(table(
    colso, go, NAMES_O,
    "Mean nRF under the other missingness patterns, pooled over both gene-tree types. The unpruned column is the "
    "reference for every pattern and averages 40 datasets with the same 200 gene trees and no taxa deleted. "
    "Random studies and fragmentary taxa average 40 datasets per column. The clade-based columns pool all levels "
    "of missing data, with 120 datasets each for variants B and OB and 40 for variant O.",
    "tab:other", ["unpr.", "$r{=}2$", "$r{=}4$", "$r{=}8$", "$f{=}0.25$", "$f{=}0.5$", "$f{=}0.75$", "B", "OB", "O"],
    [("", 1), ("Random studies", 3), ("Fragmentary taxa", 3), ("Clade-based", 3)], size="\\footnotesize", tight=True))
# timing
T = json.load(open(f"{R}/timing.json"))
TM = [("astral", "ASTRAL-III"), ("astral4", "ASTRAL-IV"), ("asteroid", "Asteroid, random starts"),
      ("asteroid_r0", "Asteroid, own start"), ("astrid2p", "ASTRID-2"), ("ape", "NJ*, BioNJ*, MVR*"),
      ("cast", "CAST")]
colst = [(ng, c) for ng in (200, 500, 1000) for c in ("full", "c4", "c8")]


def gt_(m, col):
    v = [r["secs"] for r in T if r["method"] == m and r["ngenes"] == col[0] and r["cond"] == col[1]]
    return {"mean": round(S.mean(v), 1) if v else None}


L = ["\\begin{table}[t]", "\\centering\\footnotesize",
     "\\caption{Mean running time in seconds on one core of a shared Linux server on the 101-taxon NJMerge data. "
     "Each cell averages six datasets with estimated gene trees, three replicates at each of the two ILS levels. "
     "NJ*, BioNJ* and MVR* are run in one R call on a "
     "precomputed matrix. CAST includes computing the matrix, both fills, both FastME runs and both Asteroid "
     "runs.}\\label{tab:time}",
     "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}l" + "r" * 9 + "@{}}", "\\toprule",
     " & \\multicolumn{3}{c}{200 genes} & \\multicolumn{3}{c}{500 genes} & \\multicolumn{3}{c}{1000 genes} \\\\",
     "\\cmidrule(lr){2-4} \\cmidrule(lr){5-7} \\cmidrule(lr){8-10}",
     "Method & " + " & ".join(["unpr.", "$c{=}4$", "$c{=}8$"] * 3) + " \\\\", "\\midrule"]
for m, name in TM:
    if m == "cast":
        L.append("\\midrule")
    L.append(f"{name} & " + " & ".join(f'{gt_(m, c)["mean"]:.1f}' for c in colst) + " \\\\")
L += ["\\bottomrule", "\\end{tabular*}", "\\end{table}"]
open(f"{OUT}/tab_time.tex", "w").write("\n".join(L) + "\n")
# ASTRAL-II
if os.path.exists(f"{R}/astral2_cast_v2.json"):
    A = json.load(open(f"{R}/astral2_cast_v2.json"))
    AM = [("astral", "ASTRAL-III"), ("astral4", "ASTRAL-IV"), ("astrid_sp", "SP-tree"), ("astrid_cal", "Cal-tree"),
          ("cast_sp", "CAST-SP"), ("cast_cal", "CAST-Cal"), ("cast", "CAST")]
    colsa = [(ils, c) for ils in ("high", "low") for c in CONDS]

    def ga(m, col):
        alt = {"cast_sp": "cast_cal", "astrid_sp": "astrid_cal"}  # complete matrix: one start, SP = Cal
        v = [(r["score"][m] if r["score"][m] != "FAIL" else r["score"][alt.get(m, m)])["nRF"]
             for r in A if r["ils"] == col[0] and r["cond"] == col[1]]
        return {"mean": round(S.mean(v), 4) if v else None}
    open(f"{OUT}/tab_astral2.tex", "w").write(table(
        colsa, ga, AM,
        "Mean nRF on the 201-taxon ASTRAL-II datasets with 1000 estimated gene trees, ten replicates per cell. "
        "High and low ILS are the species-tree heights of 500K and 10M generations.",
        "tab:astral2", HDR * 2, [("High ILS", 5), ("Low ILS", 5)]))
print("written to", OUT)
