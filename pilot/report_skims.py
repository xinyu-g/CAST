"""Genome-skim saturation figure for the final report, written to ../../Report/figures/fig_skims.pdf.

Data: results/full/skims_bac10.json (skims/bac10_saturation.py), the nine bac10 Web of Life clades (sets 1, 3-10;
set2 has no Skmer matrix). Columbicola (skims_columbicola_sat.json) is not pooled: the numbers quoted in the
report come from bac10 alone.

  (a) gain from saturation = mean nRF under random masking (5 replicates, averaged) minus nRF under masking of
      the largest distances, paired within set and level, pooled over the three levels (n = 27; 26 for the ape
      methods, which fail on set3 at sat30).
  (b) mean nRF under saturation masking against the percent masked, on the sets where every plotted method ran
      (all nine at 10 and 20 percent, eight at 30 percent).
Error bars are 95% bootstrap intervals of the mean (2,000 resamples), mean_ci as in report_figs.py.
The script first checks that it reproduces the numbers quoted in the report.

  python3 report_skims.py
"""
import json, os, random, statistics as S
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import figstyle  # noqa: F401  (panel letter left, title centred)
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.realpath(f"{HERE}/../../Report/figures")
os.makedirs(OUT, exist_ok=True)
# Style as in report_figs.py: aqua for trees built from the matrix (the triangle fill is one), orange for CAST's
# calibrated fill; within the aqua family, methods differ by step, marker and line style.
STYLE = {"njs": ("NJ*", "#0e6e4b", "*", (0, (4, 1.5))), "bionjs": ("BioNJ*", "#0e6e4b", "v", (0, (1, 1.2))),
         "mvrs": ("MVR*", "#0e6e4b", "^", (0, (4, 1.5, 1, 1.5))),
         "tri_fme": ("Triangle fill", "#1baf7a", "D", "-"), "spfill": ("SP-tree", "#b5461b", "o", "-"), "calpy": ("Cal-tree", "#f2a07a", "P", (0, (1, 1.2)))}
plt.rcParams.update({"font.size": 8, "font.family": "sans-serif", "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#8a8a85", "xtick.color": "#55554f", "ytick.color": "#55554f",
                     "pdf.fonttype": 42})


def mean_ci(v, seed=1):
    v = [x for x in v if x is not None]
    rng = random.Random(seed)
    bs = sorted(S.mean(rng.choices(v, k=len(v))) for _ in range(2000))
    return S.mean(v), bs[50], bs[1949]


rows = json.load(open(f"{HERE}/results/full/skims_bac10.json"))
# SP-tree add-on (skims/skims_spfill.py): same matrices and masks, merged into each row's scores
SP = {(r["set"], r["cond"], r["rep"]): r["spfill"] for r in json.load(open(f"{HERE}/results/full/skims_spfill.json"))}
for r in rows:
    v = SP.get((r["set"], r["cond"], r["rep"]))
    r["score"]["spfill"] = "FAIL" if v in (None, "FAIL") else {"nRF": v}
SETS = sorted({r["set"] for r in rows}, key=lambda s: int(s[3:]))
LEVELS = (10, 20, 30)


def err(r, m):
    v = r["score"].get(m)
    return None if v in (None, "FAIL") else v["nRF"]


def sat(s, p):
    return next(r for r in rows if r["set"] == s and r["cond"] == f"sat{p}")


def gains(m, levels=LEVELS):
    """uniform minus saturation, paired by set and level (positive = saturation hurts less)."""
    out = []
    for s in SETS:
        for p in levels:
            a = err(sat(s, p), m)
            u = [err(r, m) for r in rows if r["set"] == s and r["cond"] == f"uni{p}"]
            u = [x for x in u if x is not None]
            if a is not None and u:
                out.append(S.mean(u) - a)
    return out


def vs_njs(m, p):
    return [err(sat(s, p), m) - err(sat(s, p), "njs") for s in SETS
            if err(sat(s, p), m) is not None and err(sat(s, p), "njs") is not None]


# check against the report text
G = {m: gains(m) for m in STYLE}
print("gain (uniform - saturation), pooled:")
for m in STYLE:
    print(f"  {m:8s} {S.mean(G[m]):+.3f}  n={len(G[m])}")
print("versus NJ* under saturation:")
for m in ("tri_fme", "spfill", "calpy"):
    print(f"  {m:8s} " + "  ".join(f"{p}%: {S.mean(vs_njs(m, p)):+.3f} (n={len(vs_njs(m, p))})" for p in LEVELS))
# tolerance 0.0006: the triangle fill at 30% is exactly 0.0615 (eight sets), which the text, via numpy's float
# sum, prints as 0.062; exact arithmetic rounds it half-to-even to 0.061
TEXT = {("gain", "tri_fme"): 0.172, ("gain", "calpy"): 0.041, ("gain", "bionjs"): 0.029, ("gain", "mvrs"): 0.031,
        ("gain", "njs"): 0.039, ("tri_fme", 10): -0.010, ("tri_fme", 20): 0.047, ("tri_fme", 30): 0.062,
        ("calpy", 10): 0.089, ("calpy", 20): 0.121, ("calpy", 30): 0.096}
for (a, b), t in TEXT.items():
    got = S.mean(G[b]) if a == "gain" else S.mean(vs_njs(a, b))
    assert abs(got - t) <= 0.0006, (a, b, got, t)

fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.6, 2.6), gridspec_kw={"width_ratios": [1, 1]})

# (a) gain per method, horizontal dots with intervals
ORDER = ["njs", "bionjs", "mvrs", "tri_fme", "spfill", "calpy"]
for i, m in enumerate(ORDER):
    name, col, mk, ls = STYLE[m]
    mu, lo, hi = mean_ci(G[m])
    y = len(ORDER) - i
    a1.plot([lo, hi], [y, y], color=col, lw=1.3, solid_capstyle="butt", zorder=3)
    a1.plot(mu, y, marker=mk, color=col, ms={"*": 9, "P": 7}.get(mk, 5.5), mec="white", mew=0.6, ls="none", zorder=4)
    a1.text(hi + 0.006, y, f"{mu:.3f}", va="center", fontsize=6.8, color="#55554f")
a1.axvline(0, color="#8a8a85", lw=0.6, zorder=1)
a1.set_yticks(range(len(ORDER), 0, -1), [STYLE[m][0] for m in ORDER])
a1.set_ylim(0.4, len(ORDER) + 0.6)
a1.set_xlim(-0.02, 0.25)
a1.set_xlabel("nRF, random removal minus saturation")
a1.grid(axis="x", color="#e5e4e0", lw=0.6)
a1.tick_params(axis="y", length=0)
a1.set_title(r"$\bf{(a)}$ Gain from removing the largest distances", fontsize=8, loc="left", color="#1f1f1c")

# (b) mean nRF under saturation against percent removed, on sets where every plotted method ran
B = ["njs", "tri_fme", "spfill", "calpy"]
OFF = {"njs": -0.09, "tri_fme": -0.03, "spfill": 0.03, "calpy": 0.09}
for m in B:
    name, col, mk, ls = STYLE[m]
    ys = []
    for p in LEVELS:
        ok = [s for s in SETS if all(err(sat(s, p), k) is not None for k in B)]
        ys.append(mean_ci([err(sat(s, p), m) for s in ok]))
    xs = [i + OFF[m] for i in range(len(LEVELS))]
    a2.errorbar(xs, [y[0] for y in ys], yerr=[[y[0] - y[1] for y in ys], [y[2] - y[0] for y in ys]], color=col,
                lw=1.3, ls=ls, marker=mk, ms={"*": 8, "P": 6}.get(mk, 4.5), mec="white", mew=0.6, capsize=0,
                elinewidth=0.9, label=name, zorder=3)
a2.set_xticks(range(len(LEVELS)), [f"{p}%" for p in LEVELS])
a2.set_xlim(-0.35, len(LEVELS) - 0.65)
a2.set_ylim(0.1, 0.55)
a2.set_xlabel("distances removed (largest first)")
a2.set_ylabel("mean nRF (lower is better)")
a2.grid(axis="y", color="#e5e4e0", lw=0.6)
a2.set_title(r"$\bf{(b)}$ Accuracy under saturation", fontsize=8, loc="left", color="#1f1f1c")
h, l = a2.get_legend_handles_labels()
a2.legend(h, l, loc="lower right", ncol=2, frameon=False, fontsize=6.8, handlelength=2.6, columnspacing=1.0)

fig.tight_layout(w_pad=2.0)
fig.savefig(f"{OUT}/fig_skims.pdf", bbox_inches="tight")
print("written to", f"{OUT}/fig_skims.pdf")
