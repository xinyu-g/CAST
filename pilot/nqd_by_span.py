"""Quartet error on NJMerge by the number of groups a quartet's taxa come from, for c = 2, 4, 8."""
import glob, json, os, sys
from collections import defaultdict
import numpy as np
import dendropy
sys.path.insert(0, "/tmp/proj_pilot")
import grid, metrics

ROOT = "/tmp/proj_pilot/data/full/njm"
METHODS = ["astral", "twostage", "calfill", "astrid2p", "asteroid", "astrid2"]
FILE = {"calfill": "m.calfill.fillfme.tre", "asteroid": "m.asteroid.bestTree.newick", "twostage": "m.twostage.bestTree.newick"}

def span_counts(Pe, Pt, lab, n):
    """For every quartet: number of distinct groups (1-4) and whether est and true differ."""
    tot, err = np.zeros(5), np.zeros(5)
    for a in range(n - 3):
        t = metrics._triples(n - a - 1) + a + 1
        q = np.column_stack([np.full(len(t), a), t])
        L = np.sort(lab[q], axis=1)
        k = 1 + (np.diff(L, axis=1) != 0).sum(axis=1)
        diff = metrics._topologies(Pe, a) != metrics._topologies(Pt, a)
        tot += np.bincount(k, minlength=5); err += np.bincount(k, weights=diff, minlength=5)
    return tot, err

out = defaultdict(lambda: {"tot": np.zeros(5), "err": np.zeros(5), "runs": 0})
for d in sorted(glob.glob(f"{ROOT}/*_c[248]")):
    row = json.load(open(f"{d}/row.json"))
    if "excluded" in row:
        continue
    c = int(row["cond"][1:])
    st = dendropy.Tree.get(path=f"{d}/species.tre", schema="newick", rooting="force-rooted", preserve_underscores=True)
    taxa = sorted(l.taxon.label for l in st.leaf_node_iter())
    groups = grid.cut_groups(st, c)
    assert sorted(map(len, groups)) == sorted(row["groups"]), d
    idx = {t: i for i, t in enumerate(taxa)}
    lab = np.zeros(len(taxa), dtype=int)
    for g, members in enumerate(groups):
        for t in members:
            lab[idx[t]] = g
    n = len(taxa)
    Pt = metrics.path_lengths(metrics.read_splits(f"{d}/species.tre", taxa), n)
    for m in METHODS:
        f = f"{d}/{FILE.get(m, f'm.{m}.tre')}"
        if not metrics.ok(f):
            continue
        Pe = metrics.path_lengths(metrics.read_splits(f, taxa), n)
        tot, err = span_counts(Pe, Pt, lab, n)
        o = out[(c, m)]; o["tot"] += tot; o["err"] += err; o["runs"] += 1

print("| c | Method | runs | " + " | ".join(f"{k} groups: share / error" for k in (1, 2, 3, 4)) + " | overall nQD |")
print("|---|---|---|" + "---|" * 5)
for (c, m), o in sorted(out.items()):
    share, rate = o["tot"] / o["tot"].sum(), np.divide(o["err"], o["tot"], out=np.zeros(5), where=o["tot"] > 0)
    print(f"| {c} | {m} | {o['runs']} | " + " | ".join(f"{share[k]:.2f} / {rate[k]:.3f}" for k in (1, 2, 3, 4))
          + f" | {o['err'].sum() / o['tot'].sum():.3f} |", flush=True)
