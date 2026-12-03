"""Dot plots for the biological results of the final report (2026-11-28), written to ../../Report/figures/.

  fig_dot_bio.pdf      nRF to the published tree per method, one panel per supermatrix group (7 groups, nuclear loci)
  fig_dot_refine.pdf   study refinement: fraction of families monophyletic (9 groups) and nRF to the published tree
                       (the 5 groups with a published tree); CAST, ASTRAL-III and the refined tree
One value per method and dataset, so dots rather than boxes. Colors follow report_boxplots.py (method family); the
refined tree is a hollow dark-gray marker, since it belongs to no family of the main figures.

Sources: biological nRF as in tables/tab_bio.tex (case studies, nuclear loci); squamate refinement rows from
results/full/pyron_studies_nomito.json (2026-11-28 rerun without mitochondrial loci); mammal and Hymenoptera rows
as in tables/tab_refine.tex (unchanged runs).

  python3 report_dotplots.py
"""
import json, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import figstyle  # noqa: F401  (panel letter left, title centred)
from matplotlib.lines import Line2D
from report_boxplots import BLUE, AQUA, ORANGE, INK, MUTED, GRID, OUT, HERE

FAMC = {"search": BLUE, "matrix": AQUA, "cast": ORANGE}
BIO_METHODS = [("ASTRAL-III", "search"), ("ASTRAL-IV", "search"), ("Asteroid, random starts", "search"),
               ("ASTRID-2", "matrix"), ("NJ*", "matrix"), ("BioNJ*", "matrix"), ("Triangle fill", "matrix"),
               ("SP-tree", "cast"), ("Cal-tree", "cast"), ("CAST", "cast")]
BIO = {  # group (taxa): nRF per method in BIO_METHODS order
    "Iguania (425)":            [0.590, 0.628, 0.583, 0.571, 0.559, 0.550, 0.600, 0.597, 0.585, 0.571],
    "Serpentes (739)":          [0.609, 0.617, 0.596, 0.620, 0.655, 0.674, 0.610, 0.609, 0.635, 0.598],
    "Squamata (2,460)":         [0.593, 0.630, 0.568, 0.584, 0.646, 0.653, 0.588, 0.584, 0.609, 0.556],
    "Perciformes (712)":        [0.688, 0.707, 0.712, 0.714, 0.777, 0.781, 0.718, 0.721, 0.731, 0.695],
    "Cichliformes (459)":       [0.750, 0.800, 0.765, 0.789, 0.814, 0.807, 0.774, 0.763, 0.774, 0.748],
    "Cyprinodontiformes (178)": [0.389, 0.463, 0.371, 0.446, 0.463, 0.463, 0.389, 0.406, 0.394, 0.366],
    "Pleuronectiformes (112)":  [0.697, 0.679, 0.633, 0.670, 0.642, 0.697, 0.661, 0.661, 0.688, 0.624],
}

plt.rcParams.update({"font.size": 7, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": INK, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0,
                     "pdf.fonttype": 42})


def style(ax):
    ax.grid(axis="x", color=GRID, linewidth=0.5)
    ax.set_axisbelow(True)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)


def bio():
    n = len(BIO_METHODS)
    fig, axes = plt.subplots(2, 4, figsize=(7.0, 4.1), sharey=True)
    axes = axes.ravel()
    for k, (ax, (grp, vals)) in enumerate(zip(axes, BIO.items())):
        lo = min(vals)
        for i, ((m, fam), v) in enumerate(zip(BIO_METHODS, vals)):
            y = n - i
            ax.plot([lo, v], [y, y], color=GRID, linewidth=0.8, zorder=1)
            ax.scatter([v], [y], s=22, color=FAMC[fam], edgecolor="white", linewidth=0.6, zorder=3)
        ax.axvline(lo, color=MUTED, linewidth=0.5, linestyle=(0, (2, 2)), zorder=0)
        ax.set_yticks(range(n, 0, -1))
        ax.set_yticklabels([m for m, _ in BIO_METHODS])
        ax.set_ylim(0.4, n + 0.6)
        a, b = min(vals), max(vals)
        pad = max(0.02, 0.08 * (b - a))
        ax.set_xlim(a - pad, b + pad)
        name, taxa = grp.rsplit(" (", 1)
        ax.set_title(r"$\bf{(" + "abcdefg"[k] + r")}$ " + name + "\n" + taxa.rstrip(")") + " taxa", loc="left",
                     fontsize=7.5, color=INK, pad=3, linespacing=1.3)
        ax.set_xlabel("nRF")
        style(ax)
    ax = axes[-1]
    ax.axis("off")
    ax.legend(handles=[Line2D([], [], marker="o", linestyle="", markersize=5, markerfacecolor=c,
                              markeredgecolor="white", label=l)
                       for l, c in (("Search over gene trees", BLUE), ("Tree from the matrix", AQUA),
                                    ("CAST and its stages", ORANGE))],
              loc="center", frameon=False)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_dot_bio.pdf", bbox_inches="tight")
    plt.close(fig)


JK_KEY = {"ASTRAL-III": "astral", "ASTRAL-IV": "astral4", "Asteroid, random starts": "asteroid",
          "ASTRID-2": "astrid2p", "NJ*": "njs", "BioNJ*": "bionjs", "Triangle fill": "tri", "SP-tree": "astrid_sp",
          "Cal-tree": "astrid_cal", "CAST": "cast"}
JK_DS = {"Iguania": "pyron_Iguania", "Serpentes": "pyron_Serpentes", "Squamata": "pyron_Squamata",
         "Perciformes": "fish_Perciformes_nuc", "Cichliformes": "fish_Cichliformes_nuc",
         "Cyprinodontiformes": "fish_Cyprinodontiformes_nuc", "Pleuronectiformes": "fish_Pleuronectiformes_nuc"}


def jackknife():
    """{dataset: {method label: [nRF per jackknife replicate]}} from case_robust.jsonl + case_robust_extra.jsonl."""
    rows = {}
    for f in ("case_robust.jsonl", "case_robust_extra.jsonl"):
        path = f"{HERE}/results/full/{f}"
        if not os.path.exists(path):
            continue
        for r in map(json.loads, open(path)):
            if r["kind"] == "jack":
                rows.setdefault((r["ds"], r["x"]), {}).update(r["score"])
    out = {}
    for (ds, _), sc in rows.items():
        for lab, key in JK_KEY.items():
            v = sc.get(key)
            if isinstance(v, dict) and v.get("nrf") is not None:
                out.setdefault(ds, {}).setdefault(lab, []).append(v["nrf"])
    return out


def tint(hex_, a=0.28):
    r, g, b = (int(hex_[i:i + 2], 16) / 255 for i in (1, 3, 5))
    return (1 - a + a * r, 1 - a + a * g, 1 - a + a * b)


def bio_box():
    """Figure 5: nRF to the published tree over the leave-one-locus-out jackknife replicates (boxes), with the
    run on all loci as a black dot."""
    JK = jackknife()
    n = len(BIO_METHODS)
    fig, axes = plt.subplots(2, 4, figsize=(7.0, 4.1), sharey=True)
    axes = axes.ravel()
    for k, (ax, (grp, vals)) in enumerate(zip(axes, BIO.items())):
        name, taxa = grp.rsplit(" (", 1)
        jk = JK.get(JK_DS[name], {})
        allv = list(vals)
        for i, ((m, fam), v) in enumerate(zip(BIO_METHODS, vals)):
            y = n - i
            col = FAMC[fam]
            if jk.get(m):
                ax.boxplot([jk[m]], positions=[y], vert=False, widths=0.6, patch_artist=True, manage_ticks=False,
                           boxprops=dict(facecolor=tint(col), edgecolor=col, linewidth=0.8),
                           medianprops=dict(color=col, linewidth=1.4), whiskerprops=dict(color=col, linewidth=0.7),
                           capprops=dict(color=col, linewidth=0.7),
                           flierprops=dict(marker="o", markersize=2, markerfacecolor=col, markeredgecolor="none"))
                allv += jk[m]
            ax.scatter([v], [y], s=9, color=INK, zorder=4, linewidths=0)
        ax.set_yticks(range(n, 0, -1))
        ax.set_yticklabels([("Asteroid" if m.startswith("Asteroid") else m) for m, _ in BIO_METHODS])
        ax.set_ylim(0.4, n + 0.6)
        a, b = min(allv), max(allv)
        pad = max(0.01, 0.06 * (b - a))
        ax.set_xlim(a - pad, b + pad)
        ax.set_title(r"$\bf{(" + "abcdefg"[k] + r")}$ " + name + "\n" + taxa.rstrip(")") + " taxa", loc="left",
                     fontsize=7.5, color=INK, pad=3, linespacing=1.3)
        ax.set_xlabel("nRF")
        style(ax)
    # (h) all seven datasets: nRF of each method minus that of CAST, on all loci (one point per dataset)
    ax = axes[-1]
    ic = [m for m, _ in BIO_METHODS].index("CAST")
    for i, (m, fam) in enumerate(BIO_METHODS):
        if m == "CAST":
            continue
        y = n - i
        col = FAMC[fam]
        d = [vals[i] - vals[ic] for vals in BIO.values()]
        ax.boxplot([d], positions=[y], vert=False, widths=0.6, patch_artist=True, manage_ticks=False, showfliers=False,
                   boxprops=dict(facecolor=tint(col), edgecolor=col, linewidth=0.8),
                   medianprops=dict(color=col, linewidth=1.4), whiskerprops=dict(color=col, linewidth=0.7),
                   capprops=dict(color=col, linewidth=0.7))
        ax.scatter(d, [y] * len(d), s=7, color=INK, zorder=4, linewidths=0)
    ax.axvline(0, color=MUTED, linewidth=0.7, linestyle=(0, (2, 2)), zorder=1)
    ax.set_title(r"$\bf{(h)}$ All seven datasets" + "\n" + "on all loci", loc="left", fontsize=7.5, color=INK, pad=3,
                 linespacing=1.3)
    ax.set_xlabel("nRF $-$ nRF of CAST")
    style(ax)
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(facecolor=tint(c), edgecolor=c, label=l)
                        for l, c in (("Search over gene trees", BLUE), ("Tree from the matrix", AQUA),
                                     ("CAST and its stages", ORANGE))]
               + [Line2D([], [], marker="o", linestyle="", markersize=3.5, markerfacecolor=INK, markeredgecolor=INK,
                         label="all loci (a)\u2013(g); one dataset (h)")],
               loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(f"{OUT}/fig_box_bio.pdf", bbox_inches="tight")
    plt.close(fig)


def refine_rows():
    """[(dataset, group, (cast_f, astral_f, refined_f, n_families), (cast_nrf, astral_nrf, refined_nrf) or None)]"""
    rows = [("Mammals", "Primates", (13, 11, 8, 15), None), ("Mammals", "Carnivora", (13, 13, 10, 13), None),
            ("Mammals", "Cetartiodactyla", (15, 15, 14, 16), None), ("Mammals", "Chiroptera", (11, 11, 8, 14), None)]
    for r in json.load(open(f"{HERE}/results/full/pyron_studies_nomito.json")):
        c = r["common"]
        k = ("cast_locus", "astral_locus", "refined_hybrid")
        rows.append(("Squamates", r["clade"], tuple(c[x]["family"] for x in k) + (r["groups"]["family"],),
                     tuple(c[x]["nrf_published"] for x in k)))
    rows.append(("Hymenoptera", "Hymenoptera", (59, 57, 47, 69), (0.336, 0.387, 0.495)))
    return rows


def refine():
    rows = refine_rows()
    n = len(rows)
    series = [("CAST", ORANGE, "o", True), ("ASTRAL-III", BLUE, "o", True), ("refined tree", INK, "D", False)]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.9), sharey=True, gridspec_kw={"width_ratios": [1, 1]})
    offs = (0.18, 0.0, -0.18)
    for i, (ds, grp, fam, nrf) in enumerate(rows):
        y = n - i
        for (lab, col, mk, filled), dy, f in zip(series, offs, fam[:3]):
            a1.scatter([f / fam[3]], [y + dy], s=20, marker=mk, color=col if filled else "white", edgecolor=col,
                       linewidth=0.9 if not filled else 0.5, zorder=3)
        if nrf:
            for (lab, col, mk, filled), dy, v in zip(series, offs, nrf):
                a2.scatter([v], [y + dy], s=20, marker=mk, color=col if filled else "white", edgecolor=col,
                           linewidth=0.9 if not filled else 0.5, zorder=3)
        else:
            a2.text(0.02, y, "no published tree", va="center", ha="left", fontsize=6.5, color=MUTED,
                    transform=a2.get_yaxis_transform())
    labels = [f"{g} ({d})" if d != g else g for d, g, _, _ in rows]
    a1.set_yticks(range(n, 0, -1))
    a1.set_yticklabels(labels)
    a1.set_ylim(0.4, n + 0.6)
    for k in (4, 8):  # separators between mammals | squamates | Hymenoptera
        for ax in (a1, a2):
            ax.axhline(n - k + 0.5, color=GRID, linewidth=0.6)
    a1.set_xlim(0, 1.03)
    a1.set_xlabel("fraction of families monophyletic (higher is better)")
    a2.set_xlim(0.3, 0.8)
    a2.set_xlabel("nRF to the published tree (lower is better)")
    for ax, l in ((a1, "a"), (a2, "b")):
        style(ax)
        ax.set_title(f"({l})", loc="left", fontsize=7.5, fontweight="bold", color=INK, pad=3)
    fig.legend(handles=[Line2D([], [], marker=mk, linestyle="", markersize=5,
                               markerfacecolor=col if filled else "white", markeredgecolor=col, label=lab)
                        for lab, col, mk, filled in series],
               loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(f"{OUT}/fig_dot_refine.pdf", bbox_inches="tight")
    plt.close(fig)
    return rows


if __name__ == "__main__":
    bio()
    bio_box()
    for r in refine():
        print(r)
    print("written to", OUT)
