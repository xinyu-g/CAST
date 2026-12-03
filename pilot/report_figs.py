"""Figures for the final report (2026-11-25), written to ../../Report/figures/.

  fig_conditions.pdf  mean nRF by condition, 200 genes, estimated and true gene trees
  fig_genes.pdf       mean nRF against the number of genes, c = 2, 4, 8, both gene-tree types
  fig_time.pdf        single-core running time against the number of genes (timing.json), full / c4 / c8
Error bars are 95% bootstrap intervals of the mean (2,000 resamples). Colors are fixed categorical colors,
one per method across all figures; markers differ per method.

  python3 report_figs.py   (system python3 with matplotlib; per-run data come from report_stats.py)
"""
import json, os, random, statistics as S
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import figstyle  # noqa: F401  (panel letter left, title centred)
import report_stats as rs

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.realpath(f"{HERE}/../../Report/figures")
os.makedirs(OUT, exist_ok=True)
# Color = method family, as in report_boxplots.py (blue search over gene trees, aqua tree from the matrix, orange
# CAST and its stages); within a family, methods differ by a darker or lighter step of the hue, marker and line style.
STYLE = {"astral": ("ASTRAL-III", "#2a78d6", "o", "-"), "astral4": ("ASTRAL-IV", "#174a8c", "h", (0, (4, 1.5))),
         "asteroid": ("Asteroid, random starts", "#6aa3e6", "^", (0, (1, 1.2))),
         "asteroid_r0": ("Asteroid, own start", "#6aa3e6", "v", (0, (4, 1.5, 1, 1.5))),
         "astrid2p": ("ASTRID-2", "#1baf7a", "D", "-"), "ape": ("NJ*, BioNJ*, MVR*", "#0e6e4b", "*", (0, (4, 1.5))),
         "cast": ("CAST", "#eb6834", "s", "-"), "spfill": ("SP-tree", "#a8431c", "X", (0, (4, 1.5))),
         "calfill": ("Cal-tree", "#f2a07a", "P", (0, (1, 1.2)))}
plt.rcParams.update({"font.size": 8, "font.family": "sans-serif", "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#8a8a85", "xtick.color": "#55554f", "ytick.color": "#55554f",
                     "pdf.fonttype": 42})


def mean_ci(v, seed=1):
    v = [x for x in v if x is not None]
    rng = random.Random(seed)
    bs = sorted(S.mean(rng.choices(v, k=len(v))) for _ in range(2000))
    return S.mean(v), bs[50], bs[1949]


def draw(ax, xs, series, xlog=False, ylog=False):
    for m, ys in series.items():
        name, col, mk, ls = STYLE[m]
        mu = [y[0] for y in ys]
        err = [[y[0] - y[1] for y in ys], [y[2] - y[0] for y in ys]]
        key = m in ("astral", "cast")
        ax.errorbar(xs, mu, yerr=err, color=col, lw=2.0 if key else 1.3, ls=ls,
                    marker=mk, ms=5 if key else 4.5, mec="white", mew=0.8, capsize=0, elinewidth=0.9, label=name,
                    zorder=4 if key else 3)
    if xlog:
        ax.set_xscale("log")
    if ylog:
        ax.set_yscale("log")
    ax.grid(axis="y", color="#e5e4e0", lw=0.6)


def legend(fig, axes, ncol=None):
    # all entries on one line (ncol is ignored)
    h, l = axes.flat[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=len(h), frameon=False, fontsize=6.8, bbox_to_anchor=(0.5, 0.0),
               handlelength=2.2, columnspacing=1.0, handletextpad=0.4)


# Figure: conditions at 200 genes
sc = {ng: rs.study_combination(ng) for ng in (200, 500, 1000)}
CONDS = ["full", "u2", "c2", "c4", "c8"]
M1 = ["astral", "cast", "astral4", "asteroid", "astrid2p", "spfill", "calfill"]
fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.7), sharey=True)
for ax, gt, title in zip(axes, ("est", "true"), (r"$\bf{(a)}$ Estimated gene trees", r"$\bf{(b)}$ True gene trees")):
    ser = {m: [mean_ci([sc[200][k].get(m) for k in sc[200] if k.split("_")[2] == gt and k.split("_")[3] == c])
               for c in CONDS] for m in M1}
    draw(ax, range(len(CONDS)), ser)
    ax.set_xticks(range(len(CONDS)), ["unpruned", "uniform", "$c=2$", "$c=4$", "$c=8$"])
    ax.set_ylim(0, 0.75)
    ax.set_title(title, fontsize=8, loc="left", color="#1f1f1c")
axes[0].set_ylabel("mean nRF (lower is better)")
legend(fig, axes, 4)
fig.tight_layout(rect=(0, 0.10, 1, 1))
fig.savefig(f"{OUT}/fig_conditions.pdf", bbox_inches="tight")

# Figure: number of genes
NG = [200, 500, 1000]
M2 = ["astral", "astral4", "asteroid", "spfill", "calfill", "cast"]
fig, axes = plt.subplots(2, 3, figsize=(6.6, 4.4))
for i, gt in enumerate(("est", "true")):
    for j, c in enumerate(("c2", "c4", "c8")):
        ax = axes[i, j]
        ser = {m: [mean_ci([sc[ng][k].get(m) for k in sc[ng] if k.split("_")[2] == gt and k.split("_")[3] == c])
                   for ng in NG] for m in M2}
        draw(ax, range(len(NG)), ser)
        ax.set_xticks(range(len(NG)), [str(n) for n in NG])
        ax.set_xlim(-0.3, len(NG) - 0.7)
        ax.set_ylim(0, 0.7)
        ax.set_title(r"$\bf{(" + "abcdef"[3 * i + j] + r")}$ " + f"{'Estimated' if gt == 'est' else 'True'} gene trees, "
                     f"$c={c[1]}$", fontsize=7, loc="left", color="#1f1f1c")
    axes[i, 0].set_ylabel("mean nRF")
for ax in axes[1]:
    ax.set_xlabel("number of genes")
legend(fig, axes, 3)
fig.tight_layout(rect=(0, 0.06, 1, 1))
fig.savefig(f"{OUT}/fig_genes.pdf", bbox_inches="tight")

# Figure: running time
T = json.load(open(f"{HERE}/results/full/timing.json"))
M3 = ["astral", "astral4", "asteroid", "asteroid_r0", "astrid2p", "ape", "cast"]
fig, axes = plt.subplots(1, 3, figsize=(6.6, 2.7), sharey=True)
for ax, c, title in zip(axes, ("full", "c4", "c8"), (r"$\bf{(a)}$ Unpruned", r"$\bf{(b)}$ $c=4$", r"$\bf{(c)}$ $c=8$")):
    ser = {m: [mean_ci([r["secs"] for r in T if r["method"] == m and r["cond"] == c and r["ngenes"] == ng])
               for ng in NG] for m in M3}
    draw(ax, NG, ser, xlog=True, ylog=True)
    ax.set_xticks(NG, [str(n) for n in NG])
    ax.minorticks_off()
    ax.set_xlabel("number of genes")
    ax.set_title(title, fontsize=8, loc="left", color="#1f1f1c")
axes[0].set_ylabel("seconds on one core (log scale)")
legend(fig, axes, 4)
fig.tight_layout(rect=(0, 0.10, 1, 1))
fig.savefig(f"{OUT}/fig_time.pdf", bbox_inches="tight")
print("written to", OUT)
