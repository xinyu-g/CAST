"""Squamate case study (2026-11-15): Pyron, Burbrink & Wiens 2013 supermatrix, nuclear loci only.

Data: downloads/realdata/pyron2013/extracted (Dryad doi:10.5061/dryad.82h0m, downloaded by browser 2026-11-15):
Squamata_10_28.phy (4162 taxa, 12 loci), Squamata_Models.txt (partitions), squam_shl.tre (published ML tree).
The five mitochondrial loci (12S, 16S, cytb, ND2, ND4) are dropped, as in fish_v2.py; a taxon is kept in a locus
with >= MIN_BP non-gap sites, and in the run when it has at least one nuclear locus. Gene trees: FastTree GTR+Gamma.

References (no true tree):
  - family monophyly from the Reptile Database checklist of October 2026 (downloads/realdata/reptiledb), by species
    name, else by genus when the genus has one family, else from the July 2013 checklist (names Pyron used; its
    family is cut at the first comma and any subfamily in brackets). Taxa with no family (137 of 4162, mostly genera
    renamed after 2013) are left out of the family check, not out of the run (case_study.monophyly);
  - genus monophyly from the species names;
  - nRF to Pyron's published ML tree restricted to the retained taxa (built from all 12 loci, so not independent).

Runs: Squamata (all nuclear taxa, the scale test), Serpentes, Iguania (per clade; clade membership by family).

  python pyron.py [RUN ...]   ->  data/full/pyron_<RUN>/, results/full/pyron_<RUN>.json
"""
import collections, csv, json, os, re, subprocess, sys, time
from multiprocessing import Pool
RESCORE = "--rescore" in sys.argv  # score the tree files already in data/full/pyron_<RUN>/ without rerunning
RUNS = [a for a in sys.argv[1:] if a != "--rescore"] or ["Serpentes", "Iguania", "Squamata"]
sys.argv = sys.argv[:1] + ["/nonexistent", "1"]  # onekp parses argv at import
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dendropy
import onekp, metrics, case_study

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.realpath(f"{HERE}/../downloads/realdata")
SRC = f"{RAW}/pyron2013/extracted"
MITO = {"12S", "16S", "cytb", "ND2", "ND4"}
MIN_BP = 100
IGUANIA = {"Agamidae", "Chamaeleonidae", "Iguanidae", "Anolidae", "Dactyloidae", "Phrynosomatidae", "Tropiduridae",
           "Liolaemidae", "Leiosauridae", "Polychrotidae", "Crotaphytidae", "Corytophanidae", "Hoplocercidae",
           "Opluridae", "Leiocephalidae"}


def families():
    new = list(csv.reader(open(f"{RAW}/reptiledb/reptile_checklist_2026_10.csv")))[1:]
    old = list(csv.reader(open(f"{RAW}/reptiledb/reptile_checklist_2013_07.csv")))[1:]
    sp = {r[1].replace(" ", "_"): r[5].strip() for r in new}
    gen = collections.defaultdict(set)
    for r in new:
        gen[r[1].split()[0]].add(r[5].strip())
    sp_old = {r[0].replace(" ", "_"): r[3].split(",")[0].split("(")[0].strip() for r in old}
    order = {r[5].strip(): r[4] for r in new}

    def fam(t):
        if t in sp:
            return sp[t]
        g = gen.get(t.split("_")[0])
        return next(iter(g)) if g and len(g) == 1 else sp_old.get(t)
    return fam, order


def nuclear_loci():
    parts = {}
    for line in open(f"{SRC}/Squamata_Models.txt"):
        m = re.match(r"DNA, (\w+)_1 = (\d+) - (\d+)", line) or re.match(r"DNA, (12S|16S) = (\d+) - (\d+)", line.strip())
        if m:
            parts[m.group(1)] = (int(m.group(2)) - 1, int(m.group(3)))
    alns = {p: {} for p in parts if p not in MITO}
    for line in list(open(f"{SRC}/Squamata_10_28.phy"))[1:]:
        if line.strip():
            name, seq = line.split()
            for p in alns:
                piece = seq[parts[p][0]:parts[p][1]]
                if sum(c not in "-?Nn" for c in piece) >= MIN_BP:
                    alns[p][name] = piece
    return alns


def fasttree(path):
    tre = path.replace(".fa", ".tre")
    if not metrics.ok(tre):
        subprocess.run(f"FastTree -nt -gtr -gamma -quiet '{path}' > '{tre}'", shell=True, capture_output=True)
    return tre


FILES = {"njs": "njs.tre", "bionjs": "bionjs.tre", "mvrs": "mvrs.tre", "astrid2": "astrid2.tre",
         "astrid2p": "astrid2p.tre", "astrid2cal": "astrid2cal.tre", "astral": "astral.tre",
         "asteroid": "asteroid.bestTree.newick", "astral4": "astral4.tre", "tri": "tri.tre", "astrid_sp": "astrid_sp.tre",
         "cast_sp": "cast_sp.bestTree.newick", "astrid_cal": "astrid_cal.tre", "cast_cal": "cast_cal.bestTree.newick"}


def rescore(d, gf, ids, ref_file, groups):
    """Score an earlier run's trees (added 2026-11-16 after the Squamata run crashed in scoring). Running times
    were not saved, so secs_approx is the gap between consecutive output-file times (methods run one after another
    in analyze(); the machine was also running the complete comparisons). ASTRAL-IV is rerun if its file is empty."""
    import numpy as np
    pre = f"{d}/m"
    D, _ = onekp.matrix(gf, ids)
    off = ~np.eye(len(ids), dtype=bool)
    row = {"taxa": len(ids), "missing_frac": round(float(np.isnan(D[off]).mean()), 3), "rescored": True}
    if not metrics.ok(f"{pre}.astral4.tre"):
        _, row["astral4_no_support"] = case_study.run_astral4(gf, f"{pre}.astral4.tre")
    trees = {m: f"{pre}.{f}" for m, f in FILES.items()}
    ast = {s: float(open(f"{pre}.cast_{s}.scores.txt").read().split()[0]) for s in ("sp", "cal")}
    row["cast_pick"] = max(sorted(ast), key=ast.get)
    trees["cast"] = trees[f"cast_{row['cast_pick']}"]
    row["asteroid_score"] = ast | {"asteroid": float(open(f"{pre}.asteroid.scores.txt").read().split()[0])}
    order = ["D.csv", "njs.tre", "bionjs.tre", "mvrs.tre", "astrid2.tre", "astrid2p.tre", "astrid2cal.tre",
             "calfill.fillfme.tre", "astral.tre", "asteroid.bestTree.newick", "twostage.bestTree.newick",
             "astral4.tre", "tri.tre", "astrid_sp.tre", "cast_sp.bestTree.newick", "astrid_cal.tre",
             "cast_cal.bestTree.newick"]
    mt = [os.path.getmtime(f"{pre}.{f}") for f in order]
    gap = {f: round(b - a) for f, a, b in zip(order[1:], mt, mt[1:])}
    if "astral4_no_support" in row:
        gap.pop("astral4.tre")  # rerun just now, so its file time is not the original one
    row["secs_approx"] = {m: gap[f] for m, f in FILES.items() if f in gap}
    return row | case_study.score(trees, ids, ref_file, groups)


def run(name, alns_all, fam, order):
    def keep(t):
        f = fam(t)
        return name == "Squamata" or (name == "Serpentes" and order.get(f) == "Serpentes") or \
            (name == "Iguania" and f in IGUANIA)
    alns = {p: {t: s for t, s in a.items() if keep(t)} for p, a in alns_all.items()}
    alns = {p: a for p, a in alns.items() if len(a) >= 4}
    taxa = sorted(set().union(*alns.values()))
    ids = [f"t{i:04d}" for i in range(len(taxa))]
    rename = dict(zip(taxa, ids))
    d = f"{HERE}/data/full/pyron_{name}"
    os.makedirs(d, exist_ok=True)
    paths = []
    for p, a in sorted(alns.items()):
        f = f"{d}/{p}.fa"
        open(f, "w").write("".join(f">{rename[t]}\n{s}\n" for t, s in sorted(a.items())))
        paths.append(f)
    t0 = time.time()
    with Pool(4) as pool:
        tres = pool.map(fasttree, paths)
    gf = f"{d}/genes.tre"
    open(gf, "w").write("".join(open(t).read().strip() + "\n" for t in tres))
    json.dump(rename, open(f"{d}/taxa.json", "w"), indent=0)
    ref = dendropy.Tree.get(path=f"{SRC}/squam_shl.tre", schema="newick", preserve_underscores=True,
                            rooting="force-unrooted")
    ref.retain_taxa_with_labels(set(taxa))
    for leaf in ref.leaf_node_iter():
        leaf.taxon.label = rename[leaf.taxon.label]
    ref_file = f"{d}/reference.tre"
    open(ref_file, "w").write(onekp.clean(ref) + "\n")
    groups = {"family": {}, "genus": {}}
    for i, t in enumerate(taxa):
        if fam(t):
            groups["family"].setdefault(fam(t), set()).add(i)
        groups["genus"].setdefault(t.split("_")[0], set()).add(i)
    groups = {k: {g: frozenset(S) for g, S in v.items() if len(S) >= 2} for k, v in groups.items()}
    per_taxon = [sum(t in a for a in alns.values()) for t in taxa]
    head = {"run": name, "loci": {p: len(a) for p, a in sorted(alns.items())}, "taxa_in_reference": len(ref.leaf_nodes()),
            "no_family": sum(fam(t) is None for t in taxa), "fasttree_secs": round(time.time() - t0),
            "loci_per_taxon": {"median": sorted(per_taxon)[len(per_taxon) // 2],
                               "one_locus": sum(x == 1 for x in per_taxon)}}
    print(json.dumps(head | {"taxa": len(taxa)}), flush=True)
    row = head | (rescore(d, gf, ids, ref_file, groups) if RESCORE else case_study.analyze(d, gf, ids, ref_file, groups))
    out = f"{HERE}/results/full/pyron_{name}.json"
    if RESCORE and os.path.exists(out):  # keep the running times measured by the original run
        old = json.load(open(out))
        if "secs" in old:
            row["secs"] = old["secs"] | ({"astral4": None} if row.get("astral4_no_support") else {})
            row.pop("secs_approx", None)
    json.dump(row, open(out, "w"), indent=1)
    cnt = lambda v: v if v == "FAIL" else v["monophyletic"]
    print(json.dumps({"run": name, "missing_frac": row["missing_frac"], "cast_pick": row.get("cast_pick"),
                      "family": {m: cnt(v) for m, v in row["monophyly"].get("family", {}).items()},
                      "nrf_to_reference": row["nrf_to_reference"], "secs": row.get("secs", row.get("secs_approx"))}), flush=True)


if __name__ == "__main__":
    fam, order = families()
    alns = nuclear_loci()
    for r in RUNS:
        run(r, alns, fam, order)
