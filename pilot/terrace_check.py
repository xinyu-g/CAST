"""Identifiability (terrace) check for every method and condition (2026-11-15; proposal, planned work).

For each estimated species tree that differs from the true species tree, the check asks whether the two trees induce
the same tree on the taxa of every gene (genes with fewer than 4 taxa say nothing and are skipped). If they do, no
summary method that sees the species tree only through its restrictions to the genes (ASTRAL, Asteroid) can tell the
two trees apart: the error is a limit of the data (a terrace, Sanderson et al. 2011), not of the method. The scores
of the matrix methods depend on more than these restrictions, but the gene trees still carry no topological signal
that separates the two trees.

Restriction is compared through splits: for a binary tree T and taxon set X, T|X is determined by
{s & X : s a split of T, both sides of s & X with >= 2 taxa} (canonical side = the one without the first taxon of X).

Datasets: data/full/{njm,njm_rand,njm_frag,njm_clade}; methods as in the proposal's Table 2, with the files that
proposal_figs.py and the extra-method scripts use (fixed matrix: v2.* on njm; one-round ASTRID-Cal and CAST-Cal from
cal1.*; CAST = the start chosen in cal1.json, or by Asteroid score in njm_clade; a tie goes to CAST-Cal).

A second test, where Asteroid was also searched from the true tree (njm c2/c4/c8 via score_check.py, njm_clade via
clade_checks.py), asks whether the estimated tree induces the same tree as that searched tree on every gene
(terrace_ts). This is the comparison of the proposal's H1 paragraph (22 of 40 at c = 8 with equal scores, 20 of
them with identical restrictions).

  python terrace_check.py [workers]   ->  results/full/terrace_check.{json,md}
"""
import json, os, re, sys
from collections import defaultdict
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
SETS = ["njm", "njm_rand", "njm_frag", "njm_clade"]
score_of = lambda f: float(open(f).read().split()[0])

COMMON = {"astral3": "m.astral.tre", "asteroid": "m.asteroid.bestTree.newick"}
FILES = {
    "njm": COMMON | {"astral4": "v2.astral4.tre", "ast_r0": "v2.ast_r0.bestTree.newick", "astrid2p": "m.astrid2p.tre",
                     "njs": "v2.njs.tre", "bionjs": "v2.bionjs.tre", "mvrs": "v2.mvrs.tre", "ae": "v2.ae.fme.tre",
                     "mf": "v2.mf.fme.tre", "tri": "v2.tri.tre", "astrid_sp": "v2.spfill.tre",
                     "astrid_cal": "cal1.astrid_cal.tre", "cast_sp": "v2.cast_sp.bestTree.newick",
                     "cast_cal": "cal1.cast_cal.bestTree.newick"},
    "njm_rand": COMMON | {"njs": "m.njs.tre", "bionjs": "m.bionjs.tre", "mvrs": "m.mvrs.tre", "tri": "m.tri.tre",
                          "astrid_sp": "m.spfill.tre", "astrid_cal": "cal1.astrid_cal.tre",
                          "cast_sp": "m.cast_sp.bestTree.newick", "cast_cal": "cal1.cast_cal.bestTree.newick"},
    "njm_clade": COMMON | {"njs": "m.njs.tre", "bionjs": "m.bionjs.tre", "mvrs": "m.mvrs.tre",
                           "astrid_sp": "m.spfill.tre", "astrid_cal": "m.cal1.tre",
                           "cast_sp": "m.cast_sp.bestTree.newick", "cast_cal": "m.cast_cal.bestTree.newick"},
}
# njm_clade_extra.py outputs (EXTRA_SET for njm_rand and njm_frag); njm_rand keeps its own m.tri.tre
EXTRA = {"astral4": "x.astral4.tre", "ast_r0": "x.ast_r0.bestTree.newick", "astrid2p": "x.astrid2p.tre",
         "ae": "x.ae.fme.tre", "mf": "x.mf.fme.tre", "tri": "x.tri.tre"}
FILES["njm_frag"] = FILES["njm_rand"] | EXTRA
FILES["njm_clade"] |= EXTRA
FILES["njm_rand"] |= {k: v for k, v in EXTRA.items() if k != "tri"}
ORDER = ["astral3", "astral4", "asteroid", "ast_r0", "astrid2p", "njs", "bionjs", "mvrs", "ae", "mf", "tri",
         "astrid_sp", "astrid_cal", "cast_sp", "cast_cal", "cast"]


def parse(newick):
    """Leaf labels and the leaf sets (as label tuples) below every internal node of a Newick string."""
    s = re.sub(r"\[[^\]]*\]", "", newick.strip().rstrip(";"))
    stack, clades, labels, i = [[]], [], [], 0
    while i < len(s):
        ch = s[i]
        if ch == "(":
            stack.append([]); i += 1
        elif ch == ")":
            kids = stack.pop(); clades.append(kids); stack[-1].extend(kids); i += 1
            m = re.match(r"[^,():;]*", s[i:]); i += m.end()  # support value / branch length
        elif ch == ",":
            i += 1
        elif ch == ":":  # branch length after a clade
            i += re.match(r":[^,();]*", s[i:]).end()
        else:
            m = re.match(r"[^,():;]+", s[i:]); tok = m.group(0); i += m.end()
            lab = tok.split(":")[0].strip().strip("'")
            if lab:
                labels.append(lab); stack[-1].append(lab)
            if i < len(s) and s[i] == ":":
                i += re.match(r":[^,();]*", s[i:]).end()
    return labels, clades


def splits(newick, idx):
    """Clades of a tree as bitmasks over idx (unrooted: complements are handled in restrict)."""
    _, clades = parse(newick)
    return [sum(1 << idx[l] for l in c) for c in clades]


def restrict(masks, X):
    """Canonical non-trivial splits of the tree restricted to X (bitmask)."""
    low = X & -X
    n = bin(X).count("1")
    out = set()
    for m in masks:
        a = m & X
        k = bin(a).count("1")
        if 2 <= k <= n - 2:
            out.add(a if not a & low else X & ~a)
    return frozenset(out)


def run_one(job):
    s, d = job
    taxa, _ = parse(open(f"{d}/species.tre").read())
    idx = {t: i for i, t in enumerate(sorted(taxa))}
    genes = []
    for line in open(f"{d}/genes.tre"):
        if line.strip():
            labs, _ = parse(line)
            X = sum(1 << idx[l] for l in labs if l in idx)
            if bin(X).count("1") >= 4:
                genes.append(X)
    genes = sorted(set(genes))
    full = (1 << len(idx)) - 1
    true = splits(open(f"{d}/species.tre").read(), idx)
    true_full = restrict(true, full)
    true_r = {X: restrict(true, X) for X in genes}
    files = dict(FILES[s])
    if s == "njm_clade":
        sp, cal = (f"{d}/m.cast_{k}.scores.txt" for k in ("sp", "cal"))
        if os.path.exists(sp) and os.path.exists(cal):
            files["cast"] = files["cast_sp" if score_of(sp) > score_of(cal) else "cast_cal"]
    elif os.path.exists(f"{d}/cal1.json"):
        files["cast"] = files["cast_sp" if json.load(open(f"{d}/cal1.json"))["pick"] == "cast_sp" else "cast_cal"]
    ts = next((f"{d}/{f}" for f in ("sc.truestart.bestTree.newick", "ck.truestart.bestTree.newick")
               if os.path.exists(f"{d}/{f}")), None)  # Asteroid searched from the true tree (score_check, clade_checks)
    ts_r = None
    if ts:
        tsp = splits(open(ts).read().splitlines()[0], idx)
        ts_r = {X: restrict(tsp, X) for X in genes}
    name = os.path.basename(d.rstrip("/"))
    row = {"set": s, "run": name, "gt": "true" if "_true_" in name else "est", "n_genes": len(genes), "m": {}}
    for m, f in files.items():
        p = f"{d}/{f}"
        if not os.path.exists(p) or os.path.getsize(p) == 0:
            continue
        try:
            est = splits(open(p).read().splitlines()[0], idx)
        except (KeyError, IndexError):
            row["m"][m] = "FAIL"
            continue
        est_full = restrict(est, full)
        fn = len(true_full - est_full) / max(len(true_full), 1)
        if fn == 0:
            row["m"][m] = {"nFN": 0.0, "wrong": False}
            continue
        differ = sum(restrict(est, X) != true_r[X] for X in genes)
        row["m"][m] = {"nFN": round(fn, 4), "wrong": True, "terrace": differ == 0, "genes_differ": differ}
        if ts_r:  # same restrictions as the tree Asteroid reaches from the true tree (the proposal's H1 comparison)
            row["m"][m]["terrace_ts"] = all(restrict(est, X) == ts_r[X] for X in genes)
    return row


def cond(row):
    r = row["run"]
    return re.sub(r"\d+$", "", r.split("_")[-1]) if row["set"] == "njm_clade" else r.split("_")[-1]


def summarize(rows):
    md = ["# Terrace check (terrace_check.py)", "",
          "Per method and condition: wrong = trees that differ from the true species tree; terrace = wrong trees that",
          "induce the true tree on the taxa of every gene (so the gene trees cannot separate them); share of the",
          "error on terraces = sum of nFN over terrace trees / sum of nFN over all trees; genes differing = mean share",
          "of genes on which a wrong tree and the true tree induce different trees; same as true-start search = wrong",
          "trees with the same restrictions as Asteroid searched from the true tree / wrong trees where that tree",
          "exists. Both gene-tree types pooled.", ""]
    agg = defaultdict(lambda: defaultdict(lambda: [0, 0, 0, 0.0, 0.0, 0.0, 0, 0]))
    for r in rows:
        c = f'{r["set"]} {cond(r)}'
        for m, v in r["m"].items():
            if v == "FAIL":
                continue
            a = agg[c][m]
            a[0] += 1; a[1] += v["wrong"]; a[2] += v.get("terrace", False)
            a[3] += v["nFN"]; a[4] += v["nFN"] if v.get("terrace") else 0
            a[5] += v.get("genes_differ", 0) / max(r["n_genes"], 1)
            a[6] += "terrace_ts" in v; a[7] += v.get("terrace_ts", False)
    for c in sorted(agg):
        md += [f"## {c}", "", "| method | n | wrong | terrace | share of error on terraces | genes differing | same as true-start search |",
               "|---|---|---|---|---|---|---|"]
        for m in ORDER:
            if m in agg[c]:
                n, w, t, e, et, gd, nts, ts = agg[c][m]
                md.append(f"| {m} | {n} | {w} | {t} | " + (f"{et / e:.2f}" if e else "-") + " | "
                          + (f"{gd / w:.2f}" if w else "-") + " | " + (f"{ts} / {nts}" if nts else "-") + " |")
        md.append("")
    return "\n".join(md)


if __name__ == "__main__":
    jobs = [(s, f"{HERE}/data/full/{s}/{x}") for s in SETS for x in sorted(os.listdir(f"{HERE}/data/full/{s}"))
            if os.path.exists(f"{HERE}/data/full/{s}/{x}/species.tre") and os.path.exists(f"{HERE}/data/full/{s}/{x}/genes.tre")]
    print(len(jobs), "run dirs", flush=True)
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as p:
        rows = p.map(run_one, jobs)
    json.dump(rows, open(f"{HERE}/results/full/terrace_check.json", "w"), indent=1)
    open(f"{HERE}/results/full/terrace_check.md", "w").write(summarize(rows) + "\n")
