"""Boxplots of per-dataset nRF for the final report (2026-11-28), written to ../../Report/figures/.

  fig_box_sc200.pdf        study combination and its controls, 200 genes; rows estimated / true gene trees,
                           columns unpruned, uniform, c = 2, 4, 8
  fig_box_other.pdf        random studies, fragmentary taxa, clade-based deletion (both gene-tree types pooled)
  fig_box_astral2.pdf      201-taxon ASTRAL-II data; rows high / low ILS, columns as fig_box_sc200
  fig_box_*_supp.pdf       the same with the methods left out of the main figures
Main figures show the key methods; the supplementary versions show the rest. Boxes are horizontal (methods on the
y-axis, nRF on the x-axis), so method names are the visible labels; color encodes the method family only
(three categorical colors; the method labels carry the identity where the aqua has low contrast): blue = searches over gene trees, aqua = trees from the matrix, orange = CAST and its stages.

  python3 report_boxplots.py   (system python3 with matplotlib)
"""
import json, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import figstyle  # noqa: F401  (panel letter left, title centred)
from matplotlib.patches import Patch
import report_stats as rs

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.realpath(f"{HERE}/../../Report/figures")
os.makedirs(OUT, exist_ok=True)

BLUE, AQUA, ORANGE = "#2a78d6", "#1baf7a", "#eb6834"
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
FAMILY = {"search": ("Search over gene trees", BLUE), "matrix": ("Tree from the matrix", AQUA),
          "cast": ("CAST and its stages", ORANGE)}
LABEL = {"astral": "ASTRAL-III", "astral4": "ASTRAL-IV", "asteroid": "Asteroid",
         "asteroid_r0": "Asteroid", "astrid2p": "ASTRID-2", "astrid2": "ASTRID-2, released",
         "njs": "NJ*", "bionjs": "BioNJ*", "mvrs": "MVR*", "ae": "AE", "mf": "MF", "tri": "Triangle fill",
         "spfill": "SP-tree", "calfill": "Cal-tree", "cast_sp": "CAST-SP", "cast_cal": "CAST-Cal", "cast": "CAST",
         "astrid_sp": "SP-tree", "astrid_cal": "Cal-tree"}
FAM = {"astral": "search", "astral4": "search", "asteroid": "search", "asteroid_r0": "search",
       "astrid2p": "matrix", "astrid2": "matrix", "njs": "matrix", "bionjs": "matrix", "mvrs": "matrix",
       "ae": "matrix", "mf": "matrix", "tri": "matrix", "spfill": "cast", "calfill": "cast", "cast_sp": "cast",
       "cast_cal": "cast", "cast": "cast", "astrid_sp": "cast", "astrid_cal": "cast"}
MAIN = ["astral", "astral4", "asteroid", "astrid2p", "njs", "tri", "spfill", "calfill", "cast"]
SUPP = ["asteroid_r0", "bionjs", "mvrs", "ae", "mf", "cast_sp", "cast_cal", "cast"]
COND = [("full", "unpruned"), ("u2", "uniform"), ("c2", "$c=2$"), ("c4", "$c=4$"), ("c8", "$c=8$")]

plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": INK, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0,
                     "pdf.fonttype": 42})


def tint(hex_, a=0.28):
    r, g, b = (int(hex_[i:i + 2], 16) / 255 for i in (1, 3, 5))
    return (1 - a + a * r, 1 - a + a * g, 1 - a + a * b)


def panel(ax, values, methods, title, show_labels, letter=None):
    """values: {method: [nRF, ...]}; horizontal boxes, first method at the top; letter labels the panel."""
    rows = {m: len(methods) - i for i, m in enumerate(methods)}  # fixed row per method, first at the top
    for m in methods:
        if not values.get(m):
            continue
        p = rows[m]
        col = FAMILY[FAM[m]][1]
        ax.boxplot([values[m]], positions=[p], vert=False, widths=0.62, patch_artist=True, manage_ticks=False,
                   boxprops=dict(facecolor=tint(col), edgecolor=col, linewidth=0.9),
                   medianprops=dict(color=col, linewidth=1.6), whiskerprops=dict(color=col, linewidth=0.8),
                   capprops=dict(color=col, linewidth=0.8),
                   flierprops=dict(marker="o", markersize=2.2, markerfacecolor=col, markeredgecolor="none", alpha=0.7))
    nmax = max((len(values[m]) for m in methods if values.get(m)), default=0)
    for m in methods:  # runs that returned no tree are left out of the box; say how many
        k = nmax - len(values.get(m) or [])
        if 0 < k < nmax:
            v = sorted(values.get(m) or [0.5])
            t = ax.text(0, rows[m], f"{k}", ha="left", va="center", fontsize=10, style="italic", color=MUTED, zorder=6)
            r = ax.figure.canvas.get_renderer()
            W = t.get_window_extent(r).width / ax.get_window_extent(r).width * 1.15  # label width in axis units
            GAP = 0.025
            if v[-1] + GAP + W <= 1:      # right of this row's largest value (whisker or outlier)
                t.set_x(v[-1] + GAP)
            elif v[0] - GAP - W >= 0:     # left of this row's smallest value
                t.set_x(v[0] - GAP); t.set_ha("right")
            else:                         # no free side: over the whisker, on a white background
                t.set_x(0.02)
                t.set_bbox(dict(facecolor="white", edgecolor="none", pad=0.6))
    ax.set_yticks([rows[m] for m in methods])
    ax.set_yticklabels([LABEL[m] for m in methods])
    ax.tick_params(axis="y", labelleft=show_labels)
    ax.set_ylim(0.4, len(methods) + 0.6)
    ax.set_xlim(0, 1)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_xticklabels(["0", ".25", ".5", ".75", "1"])
    ax.grid(axis="x", color=GRID, linewidth=0.5)
    ax.set_axisbelow(True)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.set_title(title, fontsize=10, color=INK, pad=3)
    if letter:
        ax.set_title(f"({letter})", loc="left", fontsize=10, fontweight="bold", color=INK, pad=3)


def grid_fig(rows, cols, getter, methods, row_titles, col_titles, fname, xlabel="nRF"):
    h = 0.17 * len(methods) + 0.55
    fig, axes = plt.subplots(len(rows), len(cols), figsize=(7.0, h * len(rows) + 0.45), sharey=True, squeeze=False)
    for i, r in enumerate(rows):
        for j, c in enumerate(cols):
            panel(axes[i][j], getter(r, c), methods, col_titles[j] if i == 0 else "", j == 0,
                  "abcdefghijklmnop"[i * len(cols) + j])
            if i == len(rows) - 1:
                axes[i][j].set_xlabel(xlabel)
        axes[i][-1].annotate(row_titles[i], xy=(1.04, 0.5), xycoords="axes fraction", rotation=-90,
                             va="center", ha="left", fontsize=10, color=INK)
    fams = sorted({FAM[m] for m in methods}, key=["search", "matrix", "cast"].index)
    fig.legend(handles=[Patch(facecolor=tint(FAMILY[f][1]), edgecolor=FAMILY[f][1], label=FAMILY[f][0]) for f in fams],
               loc="lower center", ncol=len(fams), frameon=False, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=(0, 0.04, 0.98, 1))
    fig.savefig(f"{OUT}/{fname}", bbox_inches="tight")
    plt.close(fig)


def collect(table, keys):
    out = {}
    for k in keys:
        for m, v in table[k].items():
            if v is not None:
                out.setdefault(m, []).append(v)
    return out


def main():
    sc = rs.study_combination(200)
    g_sc = lambda gt, c: collect(sc, [k for k in sc if k.split("_")[2] == gt and k.split("_")[3] == c])
    for methods, suf in ((MAIN, ""), (SUPP, "_supp")):
        grid_fig(["est", "true"], [c for c, _ in COND], g_sc, methods, ["estimated gene trees", "true gene trees"],
                 [t for _, t in COND], f"fig_box_sc200{suf}.pdf")

    rand, frag, cla = rs.other_pattern("rand"), rs.other_pattern("frag"), rs.clade()
    pats = [("Random studies", rand, [("r2", "$r=2$"), ("r4", "$r=4$"), ("r8", "$r=8$")]),
            ("Fragmentary taxa", frag, [("f25", "$f=0.25$"), ("f50", "$f=0.5$"), ("f75", "$f=0.75$")]),
            ("Clade-based", cla, [("B", "B"), ("OB", "OB"), ("O", "O")])]

    def g_o(i, j):
        name, table, conds = pats[i]
        c = conds[j][0]
        if name == "Clade-based":
            return collect(table, [k for k in table if k.split("_")[3].rstrip("123") == c])
        return collect(table, [k for k in table if k.split("_")[3] == c])
    for methods, suf in ((MAIN, ""), (SUPP, "_supp")):
        h = 0.115 * len(methods) + 0.5  # compact: thinner rows than grid_fig
        fig, axes = plt.subplots(3, 3, figsize=(7.0, h * 3 + 0.4), sharey=True, squeeze=False)
        for i in range(3):
            for j in range(3):
                panel(axes[i][j], g_o(i, j), methods, pats[i][2][j][1], j == 0, "abcdefghi"[3 * i + j])
                if i == 2:
                    axes[i][j].set_xlabel("nRF")
            axes[i][-1].annotate(pats[i][0], xy=(1.04, 0.5), xycoords="axes fraction", rotation=-90, va="center",
                                 ha="left", fontsize=10, color=INK)
        fams = sorted({FAM[m] for m in methods}, key=["search", "matrix", "cast"].index)
        fig.legend(handles=[Patch(facecolor=tint(FAMILY[f][1]), edgecolor=FAMILY[f][1], label=FAMILY[f][0])
                            for f in fams], loc="lower center", ncol=len(fams), frameon=False,
                   bbox_to_anchor=(0.5, -0.01))
        fig.tight_layout(rect=(0, 0.04, 0.98, 1))
        fig.savefig(f"{OUT}/fig_box_other{suf}.pdf", bbox_inches="tight")
        plt.close(fig)

    A = json.load(open(f"{rs.R}/astral2_cast_v2.json"))
    alt = {"cast_sp": "cast_cal", "astrid_sp": "astrid_cal"}  # complete matrix: one start, SP = Cal

    def g_a(ils, c):
        out = {}
        for r in A:
            if r["ils"] == ils and r["cond"] == c:
                for m in ("astral", "astral4", "astrid_sp", "astrid_cal", "cast_sp", "cast_cal", "cast"):
                    v = r["score"].get(m)
                    if v in (None, "FAIL"):
                        v = r["score"].get(alt.get(m, m))
                    if isinstance(v, dict):
                        out.setdefault(m, []).append(v["nRF"])
        return out
    grid_fig(["high", "low"], [c for c, _ in COND], g_a,
             ["astral", "astral4", "astrid_sp", "astrid_cal", "cast_sp", "cast_cal", "cast"],
             ["high ILS", "low ILS"], [t for _, t in COND], "fig_box_astral2.pdf")
    print("written to", OUT)


if __name__ == "__main__":
    main()
