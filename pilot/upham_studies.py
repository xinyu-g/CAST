"""cast.py --studies on real data: the Upham et al. 2019 mammal loci labelled by source study (2026-11-19).

Upham's supermatrix was assembled from GenBank. Its author table (downloads/realdata/upham2019/allgenes.csv: gene,
accession, author list) gives the authors of every sequence, and the tip labels of the Data S2 alignments carry the
accession (species__family__order__id__taxid__accession__length). The author list stands in for the study, so
separate papers of one team share a label. For one order at a time, with the nuclear loci of upham.py (mitochondrial
loci left out; RAG1a and RAG1b kept as separate fragments here, since one species can have them from different
studies):
  - split genes: one FastTree (GTR+Gamma) gene tree per (locus fragment, study) with >= 4 species having >= 100
    non-gap sites; the study is that gene's label. RefSeq accessions (XM_, NM_, XR_, NR_: genome annotations, not in
    the author table) form one "backbone" gene per locus fragment, like the backbone genes of the simulation;
  - CAST-split / refined-split: cast.py on the split genes, with --studies;
  - refined-hybrid: CAST's tree on the original per-locus genes (data/full/upham_<ORDER>, upham_cast.py) refined with
    the split genes (study_refine.refine; taxa in no split gene are placed by CAST's tree);
  - ASTRAL-III on the split genes; ASTRAL-III and CAST on the per-locus genes from upham_cast.json.
No reference tree is used: families and genera of two or more species recovered as monophyletic (one side of a split),
on all taxa of each tree and on the taxa common to all trees.

  python upham_studies.py ORDER [ORDER ...]  ->  data/full/upham_studies_<ORDER>/, results/full/upham_studies.{json,md}
"""
import collections, csv, glob, json, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
ORDERS = sys.argv[1:] or ["PRIMATES", "CARNIVORA", "CETARTIODACTYLA", "CHIROPTERA"]
UP = os.path.realpath(f"{HERE}/../downloads/realdata/upham2019")
sys.argv = [sys.argv[0], UP]  # upham and onekp read argv[1] at import
sys.path.insert(0, HERE)
import upham, metrics, study_refine as sr
import gtm_followup as gf

R = f"{HERE}/results/full"
MIN_SITES = 100
REFSEQ = {"XM_", "NM_", "XR_", "NR_"}


def authors():
    by_gene, by_acc = {}, collections.defaultdict(set)
    for g, acc, a in csv.reader(open(f"{UP}/allgenes.csv")):
        by_gene[(g, acc)] = a
        by_acc[acc].add(a)
    return by_gene, by_acc


def split_alignments(order, ids, by_gene, by_acc):
    """{(fragment, study): {id: seq}}, label counts."""
    out, how = collections.defaultdict(dict), collections.Counter()
    for f in sorted(glob.glob(f"{upham.SRC}/*.phy")):
        g = f.split("zNumOK_")[1][:-4]
        if g in upham.MITO:
            continue
        gene = "RAG1" if g.startswith("RAG1") else g
        for line in list(open(f))[1:]:
            fields = line.split()
            if len(fields) < 2:
                continue
            parts = fields[0].strip("_").split("__")
            if len(parts) < 6 or parts[2] != order or parts[0] not in ids:
                continue
            if sum(c not in "-?Nn" for c in fields[1]) < MIN_SITES:
                continue
            acc = parts[5]
            a = by_gene.get((gene, acc)) or by_gene.get((g, acc))
            if acc[:3] in REFSEQ:  # genome annotations, one per species across the order: the backbone
                a = "backbone"
                how["RefSeq backbone"] += 1
            elif a:
                how["gene+accession"] += 1
            elif len(by_acc.get(acc, ())) == 1:
                a, _ = next(iter(by_acc[acc])), how.update(["accession only"])
            else:
                a = f"unlabelled:{acc}"
                how["unlabelled"] += 1
            out[(g, a)][ids[parts[0]]] = fields[1]
    return out, how


def restrict_tree(path, keep, out):
    return gf.restrict(path, sorted(keep), out)


def groups_of(ids_used, name_of, family):
    fam, gen = collections.defaultdict(set), collections.defaultdict(set)
    for i in ids_used:
        fam[family[name_of[i]]].add(i)
        gen[name_of[i].split("_")[0]].add(i)
    return ({k: frozenset(v) for k, v in fam.items() if len(v) >= 2},
            {k: frozenset(v) for k, v in gen.items() if len(v) >= 2})


def nrf(a, b, taxa):
    sa, sb = metrics.read_splits(a, taxa), metrics.read_splits(b, taxa)
    return round((len(sa - sb) + len(sb - sa)) / (2 * (len(taxa) - 3)), 4)


def mono(tree, taxa, groups):
    """Number of groups (>= 2 taxa) that are one side of a split of the tree, using taxon names."""
    idx = {t: i for i, t in enumerate(taxa)}
    m = upham.monophyly(tree, taxa, {k: frozenset(idx[t] for t in v) for k, v in groups.items()})
    return m if m == "FAIL" else m["monophyletic"]


def run(order, by_gene, by_acc, prev):
    d = f"{HERE}/data/full/upham_studies_{order}"
    os.makedirs(d, exist_ok=True)
    alns, family = upham.read_alignments(order)
    names = sorted(set().union(*alns.values()))
    ids = {t: f"t{i:04d}" for i, t in enumerate(names)}  # same ids as upham.py / upham_cast.py
    name_of = {v: k for k, v in ids.items()}
    assert len(names) == prev["taxa"], (order, len(names), prev["taxa"])
    split, how = split_alignments(order, ids, by_gene, by_acc)
    keys = sorted(k for k, v in split.items() if len(v) >= 4)
    studies = {a: f"s{i:03d}" for i, a in enumerate(sorted({a for _, a in keys} - {"backbone"}))}
    studies["backbone"] = "backbone"
    lines, labels = [], []
    for g, a in keys:
        fa, tre = f"{d}/{g}.{studies[a]}.fa", f"{d}/{g}.{studies[a]}.tre"
        if not metrics.ok(tre):
            open(fa, "w").write("".join(f">{t}\n{s}\n" for t, s in sorted(split[(g, a)].items())))
            subprocess.run(f"FastTree -nt -gtr -gamma -quiet '{fa}' > '{tre}'", shell=True, capture_output=True)
        lines.append(open(tre).read().strip())
        labels.append(studies[a])
    genes, lab = f"{d}/genes_split.tre", f"{d}/genes_split.studies"
    open(genes, "w").write("\n".join(lines) + "\n")
    open(lab, "w").write("\n".join(labels) + "\n")
    json.dump({v: k for k, v in studies.items()}, open(f"{d}/studies.json", "w"), indent=1)
    split_taxa = sorted({t for k in keys for t in split[k]})
    trees = {"cast_locus": prev["trees"]["cast"], "astral_locus": prev["trees"]["astral"]}
    # refined-hybrid: per-locus CAST refined with the split genes
    trees["refined_hybrid"], info_h = sr.refine(genes, labels, prev["trees"]["cast"], f"{d}/hybrid")
    # split-only: CAST and refined on the split genes
    if not metrics.ok(f"{d}/split.cast.tre"):
        subprocess.run([sys.executable, f"{HERE}/cast.py", genes, f"{d}/split", "--studies", lab],
                       capture_output=True, text=True)
    info_s = json.load(open(f"{d}/split.cast.json")).get("refine", {})
    trees["cast_split"] = f"{d}/split.cast.tre"
    trees["refined_split"] = f"{d}/split.refined.tre" if info_s.get("used") else f"{d}/split.cast.tre"
    if not metrics.ok(f"{d}/split.astral.tre"):
        with open(f"{d}/split.astral.log", "w") as log:
            subprocess.run(["java", "-Xmx8g", "-jar", sr.ASTRAL_JAR, "-i", genes, "-o", f"{d}/split.astral.tre"],
                           stdout=subprocess.DEVNULL, stderr=log)
    trees["astral_split"] = f"{d}/split.astral.tre"
    # evaluation: on each tree's own taxa, and on the taxa common to all trees (the split taxa)
    row = {"order": order, "taxa": len(names), "split_taxa": len(split_taxa), "split_genes": len(keys),
           "studies": len(studies), "labels": dict(how), "refine_hybrid": info_h, "refine_split": info_s,
           "genes_per_study": sorted(collections.Counter(labels).values(), reverse=True)[:10],
           "own": {}, "common": {}}
    fam_all, gen_all = groups_of(list(name_of), name_of, family)
    fam_c, gen_c = groups_of(split_taxa, name_of, family)
    row["groups"] = {"own_families": len(fam_all), "own_genera": len(gen_all),
                     "common_families": len(fam_c), "common_genera": len(gen_c)}
    for m, t in trees.items():
        if not metrics.ok(t):
            row["own"][m] = row["common"][m] = "FAIL"
            continue
        taxa_t = sorted(l.taxon.label for l in gf.utree(t).leaf_node_iter())
        fa, ge = groups_of(taxa_t, name_of, family)
        row["own"][m] = {"taxa": len(taxa_t), "families": [mono(t, taxa_t, fa), len(fa)],
                         "genera": [mono(t, taxa_t, ge), len(ge)]}
        rt = restrict_tree(t, split_taxa, f"{d}/eval.{m}.common.tre")
        row["common"][m] = {"families": mono(rt, split_taxa, fam_c), "genera": mono(rt, split_taxa, gen_c)}
    # how far each refined tree moved from its CAST tree
    row["nrf_refined_vs_cast"] = {
        "hybrid": nrf(trees["refined_hybrid"], trees["cast_locus"], sorted(name_of)),
        "split": nrf(trees["refined_split"], trees["cast_split"], split_taxa)}
    print(json.dumps({k: row[k] for k in ("order", "split_taxa", "split_genes", "studies", "common")}), flush=True)
    return row


def main():
    by_gene, by_acc = authors()
    prev = {r["order"]: r for r in json.load(open(f"{R}/upham_cast.json"))}
    rows = [run(o, by_gene, by_acc, prev[o]) for o in ORDERS]
    json.dump(rows, open(f"{R}/upham_studies.json", "w"), indent=1)
    ms = ["cast_locus", "astral_locus", "refined_hybrid", "cast_split", "astral_split", "refined_split"]
    md = ["# cast.py --studies on the Upham et al. 2019 mammal loci labelled by study (upham_studies.py)\n",
          "Families / genera (>= 2 species) recovered as monophyletic. \"common\" = all trees restricted to the taxa in "
          "the split genes. locus = original per-locus gene trees (upham_cast.py); split = one gene tree per (locus "
          "fragment, study); refined_hybrid = per-locus CAST refined with the split genes.\n",
          "| order | taxa (split) | split genes | studies | groups (common fam / gen) | " + " | ".join(ms) + " |",
          "|---" * (5 + len(ms)) + "|"]
    for r in rows:
        cell = lambda m: ("FAIL" if r["common"][m] == "FAIL" else f"{r['common'][m]['families']} / {r['common'][m]['genera']}")
        md.append(f"| {r['order']} | {r['taxa']} ({r['split_taxa']}) | {r['split_genes']} | {r['studies']} | "
                  f"{r['groups']['common_families']} / {r['groups']['common_genera']} | " + " | ".join(cell(m) for m in ms) + " |")
    md += ["", "On each tree's own taxa (families, genera monophyletic / total):\n",
           "| order | " + " | ".join(ms) + " |", "|---" * (1 + len(ms)) + "|"]
    for r in rows:
        cell = lambda m: ("FAIL" if r["own"][m] == "FAIL" else
                          f"{r['own'][m]['families'][0]}/{r['own'][m]['families'][1]}, {r['own'][m]['genera'][0]}/{r['own'][m]['genera'][1]} ({r['own'][m]['taxa']} taxa)")
        md.append(f"| {r['order']} | " + " | ".join(cell(m) for m in ms) + " |")
    md += ["", "Refinement details and labels:\n"]
    for r in rows:
        md.append(f"- {r['order']}: labels {r['labels']}; genes per study (top 10) {r['genes_per_study']}; nRF refined "
                  f"vs CAST: hybrid {r['nrf_refined_vs_cast']['hybrid']:.3f}, split {r['nrf_refined_vs_cast']['split']:.3f}; "
                  f"hybrid {r['refine_hybrid']}; split {r['refine_split']}")
    open(f"{R}/upham_studies.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
