"""Leave-one-locus-out jackknife on the biological supermatrices (2026-11-30), from case_robust.jsonl.

Per dataset, the paired nRF difference CAST - ASTRAL-III and CAST - Asteroid (random starts) in each jackknife
replicate (negative = CAST closer to the published tree). One dot per replicate, a bar at the mean, and the count of
replicates where CAST is closer / tied / farther at the right.

  python report_robust.py  ->  Report/figures/fig_robust.pdf (+ Project_Proposal/figures)
"""
import json, os, shutil, statistics as S
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import figstyle  # noqa: F401  (panel letter left, title centred)
from report_boxplots import ORANGE, INK, MUTED, GRID, OUT, HERE

ROWS = [json.loads(l) for l in open(f"{HERE}/results/full/case_robust.jsonl")]
DS = [("pyron_Iguania", "Iguania"), ("pyron_Serpentes", "Serpentes"), ("pyron_Squamata", "Squamata"),
      ("fish_Perciformes_nuc", "Perciformes"), ("fish_Cichliformes_nuc", "Cichliformes"),
      ("fish_Cyprinodontiformes_nuc", "Cyprinodontiformes"), ("fish_Pleuronectiformes_nuc", "Pleuronectiformes")]
COMP = [("astral", "CAST $-$ ASTRAL-III"), ("asteroid", "CAST $-$ Asteroid, random starts")]

plt.rcParams.update({"font.size": 7, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": INK, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0,
                     "pdf.fonttype": 42})


def diffs(ds, m):
    out = []
    for r in ROWS:
        if r["kind"] == "jack" and r["ds"] == ds:
            s = r["score"]
            if s.get("cast") and s.get(m) and s["cast"].get("nrf") is not None and s[m].get("nrf") is not None:
                out.append(s["cast"]["nrf"] - s[m]["nrf"])
    return out


fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.6), sharey=True)
lim = max(abs(d) for ds, _ in DS for m, _ in COMP for d in diffs(ds, m)) * 1.08
summary = {}
for k, (ax, (m, title)) in enumerate(zip(axes, COMP)):
    for i, (ds, name) in enumerate(DS):
        y = len(DS) - 1 - i
        d = diffs(ds, m)
        w, t, l = sum(x < 0 for x in d), sum(x == 0 for x in d), sum(x > 0 for x in d)
        summary.setdefault(name, {})[m] = {"n": len(d), "mean": round(S.mean(d), 4), "wtl": [w, t, l]}
        jit = [((j % 5) - 2) * 0.07 for j in range(len(d))]
        ax.scatter(d, [y + jj for jj in jit], s=10, color=ORANGE, alpha=0.75, linewidths=0.4,
                   edgecolors="white", zorder=3)
        mu = S.mean(d)
        ax.plot([mu, mu], [y - 0.32, y + 0.32], color=INK, linewidth=1.4, zorder=4)
        ax.text(1.02, y, f"{w}/{t}/{l}", transform=ax.get_yaxis_transform(), va="center", ha="left",
                fontsize=6.5, color=INK)
    ax.text(1.02, len(DS) - 0.35, "closer/tied/\nfarther", transform=ax.get_yaxis_transform(), va="bottom",
            ha="left", fontsize=6, color=MUTED, linespacing=0.95)
    ax.axvline(0, color=MUTED, linewidth=0.6, linestyle=(0, (2, 2)), zorder=1)
    ax.set_xlim(-lim, lim)
    ax.grid(axis="x", color=GRID, linewidth=0.5)
    ax.set_axisbelow(True)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.set_title(f"({'ab'[k]}) {title}", loc="left", fontsize=7.5, color=INK)
    ax.set_xlabel("Difference in nRF to the published tree")
axes[0].set_yticks(range(len(DS)))
axes[0].set_yticklabels([n for _, n in DS][::-1])
fig.tight_layout(w_pad=4.5)
os.makedirs(f"{OUT}/../figures", exist_ok=True)
dst = os.path.realpath(f"{HERE}/../../Report/figures/fig_robust.pdf")
fig.savefig(dst, bbox_inches="tight")
shutil.copy(dst, os.path.realpath(f"{HERE}/../../Project_Proposal/figures/fig_robust.pdf"))
json.dump(summary, open(f"{HERE}/results/full/robust_fig_summary.json", "w"), indent=1)
print(json.dumps(summary, indent=1))
print("written", dst)
