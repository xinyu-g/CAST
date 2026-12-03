"""Scaling figure for the final report: ASTRAL-II Dataset II scaling series (1000 estimated gene trees).

  fig_scaling.pdf  (a) mean nRF against the number of taxa, unpruned; (b) the same at c = 4;
                   (c) single-core running time of CAST and ASTRAL-III, unpruned and c = 4
Inputs are the per-run row.json files copied from ada into results/full/astral2_scale_rows/<run>/row.json
(run = n<N>_<rep>_est_<full|c4>). Missing scores or times (e.g. an unfinished ASTRAL-III run) are skipped and
the per-cell counts are printed. Style, colors, mean_ci and legend placement follow report_figs.py.
On the unpruned data the matrix is complete, so the SP-tree equals the Cal-tree; the Cal-tree also equals the CAST tree
on all 40 unpruned replicates, so panel (a) draws only ASTRAL-III and CAST (the table still lists the Cal-tree).

  python3 report_scaling.py   (system python3 with matplotlib)
"""
import glob, json, os, random, shutil, statistics as S
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import figstyle  # noqa: F401  (panel letter left, title centred)
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
ROWS = f"{HERE}/results/full/astral2_scale_rows"
OUT = os.path.realpath(f"{HERE}/../../Report/figures")
COPY = os.path.realpath(f"{HERE}/../../Project_Proposal/figures")
os.makedirs(OUT, exist_ok=True)
os.makedirs(COPY, exist_ok=True)

# Same STYLE as report_figs.py (color = method family; darker/lighter step, marker and line style within a family).
STYLE = {"astral": ("ASTRAL-III", "#2a78d6", "o", "-"), "astral4": ("ASTRAL-IV", "#174a8c", "h", (0, (4, 1.5))),
         "asteroid": ("Asteroid, random starts", "#6aa3e6", "^", (0, (1, 1.2))),
         "asteroid_r0": ("Asteroid, own start", "#6aa3e6", "v", (0, (4, 1.5, 1, 1.5))),
         "astrid2p": ("ASTRID-2", "#1baf7a", "D", "-"), "ape": ("NJ*, BioNJ*, MVR*", "#0e6e4b", "*", (0, (4, 1.5))),
         "cast": ("CAST", "#eb6834", "s", "-"), "spfill": ("SP-tree", "#a8431c", "X", (0, (4, 1.5))),
         "calfill": ("Cal-tree", "#f2a07a", "P", (0, (1, 1.2)))}
plt.rcParams.update({"font.size": 8, "font.family": "sans-serif", "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#8a8a85", "xtick.color": "#55554f", "ytick.color": "#55554f",
                     "pdf.fonttype": 42})
# row.json score keys -> STYLE keys
KEY = {"astral": "astral", "cast": "cast", "astrid_sp": "spfill", "astrid_cal": "calfill"}


def mean_ci(v, seed=1):
    v = [x for x in v if x is not None]
    rng = random.Random(seed)
    bs = sorted(S.mean(rng.choices(v, k=len(v))) for _ in range(2000))
    return S.mean(v), bs[50], bs[1949]


rows = [json.load(open(f)) for f in sorted(glob.glob(f"{ROWS}/*/row.json"))]
NS = [100, 200, 500, 1000]
XS = [n + 1 for n in NS]


def vals(cond, n, what, m):
    out = []
    for r in rows:
        if r["cond"] != cond or r["ils"] != f"n{n}":
            continue
        if what == "nRF" and "astral" not in r["score"]:  # matched replicates: only where ASTRAL-III finished
            continue
        if what == "nRF":
            out.append(r["score"].get(m, {}).get("nRF"))
        else:
            out.append(r["secs"].get(m))
    return [x for x in out if x is not None]


def draw(ax, cond, methods, what="nRF", ls_override=None, label_suffix=""):
    for m in methods:
        name, col, mk, ls = STYLE[KEY[m]]
        if ls_override is not None:
            ls = ls_override
        st = [mean_ci(vals(cond, n, what, m)) for n in NS]
        mu = [s[0] for s in st]
        err = [[s[0] - s[1] for s in st], [s[2] - s[0] for s in st]]
        key = m in ("astral", "cast")
        ax.errorbar(XS, mu, yerr=err, color=col, lw=2.0 if key else 1.3, ls=ls, marker=mk,
                    ms=5 if key else 4.5, mec="white", mew=0.8, capsize=0, elinewidth=0.9,
                    label=name + label_suffix, zorder=4 if key else 3)


def axis(ax, title):
    ax.set_xscale("log")
    ax.set_xticks(XS, [str(x) for x in XS])
    ax.minorticks_off()
    ax.set_xlim(80, 1250)
    ax.set_xlabel("number of taxa")
    ax.grid(axis="y", color="#e5e4e0", lw=0.6)
    ax.set_title(title, fontsize=8, loc="left", color="#1f1f1c")


def scaling_row(axes):
    draw(axes[0], "full", ["astral", "cast"])  # Cal-tree = CAST on every unpruned replicate, so not drawn
    draw(axes[1], "c4", ["astral", "cast", "astrid_sp", "astrid_cal"])
    for ax, t in zip(axes[:2], TITLES[:2]):
        axis(ax, t)
        ax.set_ylim(0, max(axes[0].get_ylim()[1], axes[1].get_ylim()[1]))
    axes[0].set_ylabel("mean nRF")
    ax = axes[2]  # time: CAST and ASTRAL-III, solid = unpruned, dashed = c = 4
    draw(ax, "full", ["astral", "cast"], what="secs", ls_override="-")
    draw(ax, "c4", ["astral", "cast"], what="secs", ls_override=(0, (4, 1.5)))
    ax.set_yscale("log")
    axis(ax, TITLES[2])
    ax.set_ylabel("seconds on one core")
    h, l = axes[1].get_legend_handles_labels()
    h += [Line2D([], [], color="#55554f", lw=1.3, ls="-"), Line2D([], [], color="#55554f", lw=1.3, ls=(0, (4, 1.5)))]
    l += ["time: unpruned", "time: $c=4$"]
    return h, l


# Stand-alone scaling figure (kept for reference)
TITLES = (r"$\bf{(a)}$ Unpruned", r"$\bf{(b)}$ $c=4$", r"$\bf{(c)}$ Running time")
fig, axes = plt.subplots(1, 3, figsize=(6.6, 2.2))
h, l = scaling_row(axes)
fig.legend(h, l, loc="lower center", ncol=6, frameon=False, fontsize=6.8, bbox_to_anchor=(0.5, 0.0))
fig.tight_layout(rect=(0, 0.08, 1, 1))
fig.savefig(f"{OUT}/fig_scaling.pdf", bbox_inches="tight")
shutil.copy(f"{OUT}/fig_scaling.pdf", f"{COPY}/fig_scaling.pdf")
plt.close(fig)

# Combined Section 4.3 figure: 201-taxon boxes pooled over c = 2, 4, 8 (top) and the scaling series (bottom)
import report_boxplots as rb  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
A = json.load(open(f"{HERE}/results/full/astral2_cast_v2.json"))
M201 = ["astral", "astral4", "astrid_sp", "astrid_cal", "cast_sp", "cast_cal", "cast"]


def pooled(ils):
    out = {}
    for r in A:
        if r["ils"] == ils and r["cond"] in ("c2", "c4", "c8"):
            for m in M201:
                v = r["score"].get(m)
                if isinstance(v, dict):
                    out.setdefault(m, []).append(v["nRF"])
    return out


fig = plt.figure(figsize=(6.6, 4.3))
top, bot = fig.subfigures(2, 1, height_ratios=[1.75, 2.35])
ta = top.subplots(1, 2, sharey=True)
for k, (ax, ils, t) in enumerate(zip(ta, ("high", "low"), ("201 taxa, high ILS", "201 taxa, low ILS"))):
    rb.panel(ax, pooled(ils), M201, t, k == 0, "ab"[k])
    ax.set_xlim(0, 0.83)
    ax.set_xticks([0, 0.25, 0.5, 0.75], ["0", ".25", ".5", ".75"])
    ax.set_xlabel("nRF")
fams = ["search", "cast"]
fam_handles = [Patch(facecolor=rb.tint(rb.FAMILY[f][1]), edgecolor=rb.FAMILY[f][1], label=rb.FAMILY[f][0]) for f in fams]
top.subplots_adjust(left=0.17, right=0.99, bottom=0.2, top=0.88, wspace=0.08)
ba = bot.subplots(1, 2)
DASH = (0, (4, 1.5))
# (c) mean nRF: c = 4 solid (with both starting trees), unpruned dashed (Cal-tree = CAST there, so not drawn)
draw(ba[0], "c4", ["astral", "cast", "astrid_sp", "astrid_cal"])
draw(ba[0], "full", ["astral", "cast"], ls_override=DASH, label_suffix=" ")
axis(ba[0], r"$\bf{(c)}$")
ba[0].set_ylim(0, None)
ba[0].set_ylabel("mean nRF")
# (d) running time, same line styles
draw(ba[1], "c4", ["astral", "cast"], what="secs")
draw(ba[1], "full", ["astral", "cast"], what="secs", ls_override=DASH, label_suffix=" ")
ba[1].set_yscale("log")
axis(ba[1], r"$\bf{(d)}$")
ba[1].set_ylabel("seconds on one core")
# legend: one entry per method (solid style) plus the line-style key
hh, ll = ba[0].get_legend_handles_labels()
keep = [(h, l) for h, l in zip(hh, ll) if not l.endswith(" ")]
for h, _ in keep:
    try:
        h[0].set_linestyle("-")
    except Exception:
        pass
h = [k[0] for k in keep] + [Line2D([], [], color="#55554f", lw=1.3, ls="-"), Line2D([], [], color="#55554f", lw=1.3, ls=DASH)]
l = [k[1] for k in keep] + ["$c=4$", "unpruned"]
h = fam_handles + h
l = [x.get_label() for x in fam_handles] + l
bot.legend(h, l, loc="lower center", ncol=len(h), frameon=False, fontsize=6.2, bbox_to_anchor=(0.5, 0.0),
           handlelength=1.8, columnspacing=0.9, handletextpad=0.4)
bot.subplots_adjust(left=0.17, right=0.99, bottom=0.25, top=0.9, wspace=0.3)
fig.savefig(f"{OUT}/fig_scale.pdf", bbox_inches="tight")
shutil.copy(f"{OUT}/fig_scale.pdf", f"{COPY}/fig_scale.pdf")
plt.close(fig)

# Summary table
print(f"{'cond':5} {'N':>5} " + " ".join(f"{m:>16}" for m in ("astral", "cast", "astrid_sp", "astrid_cal"))
      + f" {'CAST s':>14} {'ASTRAL-III s':>14}")
for cond in ("full", "c4"):
    for n in NS:
        cells = []
        for m in ("astral", "cast", "astrid_sp", "astrid_cal"):
            v = vals(cond, n, "nRF", m)
            cells.append(f"{S.mean(v):.4f} (n={len(v)})" if v else "-")
        for m in ("cast", "astral"):
            v = vals(cond, n, "secs", m)
            cells.append(f"{S.mean(v):.1f} (n={len(v)})" if v else "-")
        print(f"{cond:5} {n + 1:>5} " + " ".join(f"{c:>16}" for c in cells[:4]) + " " + " ".join(f"{c:>14}" for c in cells[4:]))
print("written", f"{OUT}/fig_scaling.pdf", "and", f"{COPY}/fig_scaling.pdf")
