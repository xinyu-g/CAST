"""Gate 1: study-structured masking of a real genome-skim distance matrix (Columbicola, Boyd et al. 2017).

The Skmer matrix (Jukes-Cantor, `skmer distance -t`; Skmer's 5.0 = saturated, treated as missing) is masked with
the pilot's study model: the rooted ASTRAL reference tree is cut into c clades (grid.cut_groups), each clade is
one study plus 2 outgroups from the nearest clade, and a backbone study holds 2 taxa from every clade. A pair is
observed when both taxa are in one study. Skim distances are pairwise, so combining studies only removes cells;
there is no gene-tree averaging and hence no H1b averaging bias to measure here.

Methods on each masked matrix: NJ*, BioNJ*, MVR* (ape), calpy (calibrated ASTRID-2 in Python, from UPGMA*), the
Xia stand-in (calpy with a = 0, b = 1) and the JolyTree triangle fill + FastME. FastME on the complete matrix is
the reference point. Scores are nRF and nQD against the ASTRAL tree of 977 genes.

  python columbicola_masked.py <skmer matrix> <reference nexus> <map tsv> <work dir> [reps]
"""
import csv, json, os, random, re, sys
import numpy as np
import dendropy
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import pilot, grid, metrics, corrected as co, tree_free as tf
from analyze_full import summarize, fmt

MAT, NEX, MAP, WORK = sys.argv[1:5]
REPS = int(sys.argv[5]) if len(sys.argv) > 5 else 10
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = f"{HERE}/results/full"
CONDS = (2, 4, 8)
METHODS = ["njs", "bionjs", "mvrs", "calpy", "xia", "tri_fme"]

def read_matrix(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path) if l.strip()]
    names = rows[0][1:]
    M = {r[0]: r[1:] for r in rows[1:]}
    taxa = sorted(names)
    idx = {t: names.index(t) for t in taxa}
    D = np.array([[float(M[a][idx[b]]) for b in taxa] for a in taxa])
    return D, taxa

def reference(taxa):
    keep = {r["tip"]: r["run"] for r in csv.DictReader(open(MAP), delimiter="\t") if r["run"]}
    line = next(l for l in open(NEX) if l.lstrip().startswith("tree ASTRALTree"))
    s = re.sub(r"\[&[^\]]*\]", "", line.split("=", 1)[1]).strip()
    t = dendropy.Tree.get(data=s, schema="newick", preserve_underscores=True, rooting="force-rooted")
    t.retain_taxa_with_labels(list(keep))
    for l in t.leaf_node_iter():
        l.taxon.label = keep[l.taxon.label]
    assert sorted(l.taxon.label for l in t.leaf_node_iter()) == taxa
    path = f"{WORK}/reference_astral.tre"
    open(path, "w").write(t.as_string(schema="newick", suppress_rooting=True, suppress_edge_lengths=True))
    return t, path

def observed(stree, taxa, c, rng):
    sets = [sorted(S) for S in grid.cut_groups(stree, c)]  # as grid.presence: small early lineages join a clade
    pdm = stree.phylogenetic_distance_matrix()
    lab = {x.label: x for x in stree.taxon_namespace}
    studies = []
    for i, S in enumerate(sets):
        j = min((pdm(lab[S[0]], lab[O[0]]), j) for j, O in enumerate(sets) if j != i)[1]
        studies.append(set(S) | set(rng.sample(sorted(sets[j]), min(2, len(sets[j])))))
    studies.append(set().union(*(rng.sample(sorted(S), min(2, len(S))) for S in sets)))
    k = {t: i for i, t in enumerate(taxa)}
    O = np.zeros((len(taxa), len(taxa)), dtype=bool)
    for S in studies:
        ix = [k[t] for t in S]
        O[np.ix_(ix, ix)] = True
    return O, sets

def run(D, taxa, pre, ref, groups):
    N = np.where(np.isnan(D), 0.0, 1.0)
    trees = pilot.distance_methods(D, N, taxa, pre)
    trees["calpy"] = co.astrid_py(D, taxa, f"{pre}.calpy")
    trees["xia"] = tf.xia(D, taxa, f"{pre}.xia")
    F, fb = tf.triangle_fill(D)
    trees["tri_fme"] = tf.fastme(F, taxa, f"{pre}.tri")
    return {m: metrics.score(t, ref, taxa, groups) for m, t in trees.items()}, int(fb)

def main():
    os.makedirs(WORK, exist_ok=True)
    D, taxa = read_matrix(MAT)
    sat = D >= 5.0
    D[sat] = np.nan
    np.fill_diagonal(D, 0)
    stree, ref = reference(taxa)
    rows = [{"cond": "full", "rep": 0, "missing_frac": round(float(np.isnan(D).sum() / (len(D) ** 2 - len(D))), 4),
             "saturated_pairs": int(sat.sum() // 2)}]
    rows[0]["score"], rows[0]["tri_fallback"] = run(D, taxa, f"{WORK}/full", ref, None)
    print(json.dumps(rows[0]), flush=True)
    for c in CONDS:
        for rep in range(1, REPS + 1):
            O, sets = observed(stree, taxa, c, random.Random(rep * 1000 + c))
            Dm = np.where(O, D, np.nan)
            np.fill_diagonal(Dm, 0)
            off = ~np.eye(len(D), dtype=bool)
            r = {"cond": f"c{c}", "rep": rep, "missing_frac": round(float(np.isnan(Dm[off]).mean()), 4),
                 "group_sizes": [len(S) for S in sets]}
            r["score"], r["tri_fallback"] = run(Dm, taxa, f"{WORK}/c{c}_{rep}", ref, sets)
            print(json.dumps({k: r[k] for k in ("cond", "rep", "missing_frac")} |
                             {"nRF": {m: v if v == "FAIL" else v["nRF"] for m, v in r["score"].items()}}), flush=True)
            rows.append(r)
    json.dump(rows, open(f"{RES}/skims_columbicola.json", "w"), indent=1)
    md = ["# Gate 1: Columbicola genome skims (61 taxa, Skmer JC distances), study-structured masking", "",
          f"Complete matrix: {rows[0]['saturated_pairs']} saturated pairs (Skmer 5.0, treated as missing). "
          "Reference: ASTRAL tree of Boyd et al. 2017 (977 genes). Masked runs: 10 random draws of outgroups and backbone per c.", ""]
    for metric in ("nRF", "nQD"):
        md += [f"## Mean {metric}", "", "| cond | n | missing | " + " | ".join(METHODS + ["fastme"]) + " |", "|" + "---|" * (len(METHODS) + 4)]
        for cond in ["full"] + [f"c{c}" for c in CONDS]:
            R = [r for r in rows if r["cond"] == cond]
            cells = []
            for m in METHODS + ["fastme"]:
                v = [r["score"].get(m) for r in R if m in r["score"]]
                ok = [x[metric] for x in v if x not in (None, "FAIL")]
                cells.append(("-" if not ok else f"{np.mean(ok):.3f}") + (f" ({len(v) - len(ok)}F)" if len(v) > len(ok) else ""))
            md.append(f"| {cond} | {len(R)} | {np.mean([r['missing_frac'] for r in R]):.2f} | " + " | ".join(cells) + " |")
        md += ["", f"## Paired differences ({metric}, first − second, all masked runs)", "", "| pair | diff [95% CI] |", "|---|---|"]
        masked = [r for r in rows if r["cond"] != "full"]
        for a, b in (("calpy", "tri_fme"), ("calpy", "xia"), ("calpy", "njs"), ("calpy", "bionjs"), ("calpy", "mvrs"), ("tri_fme", "njs")):
            d = []
            for r in masked:
                x, y = r["score"].get(a), r["score"].get(b)
                d.append(None if x in (None, "FAIL") or y in (None, "FAIL") else x[metric] - y[metric])
            md.append(f"| {a} − {b} | {fmt(summarize(d))} |")
        md.append("")
    open(f"{RES}/skims_columbicola.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))

if __name__ == "__main__":
    main()
